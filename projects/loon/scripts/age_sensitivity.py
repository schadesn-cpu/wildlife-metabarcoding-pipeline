#!/usr/bin/env python3
"""
age_sensitivity.py -- Should any age classes be dropped from the loon cohort?
(1) community-outlier check for each non-adult vs the adult group
(2) PERMANOVA sensitivity on Disease_vs_Trauma and EcoSeason under progressive
    exclusion of Chick -> HatchYearJuv -> Subadult.
"""
import argparse, sys
import numpy as np
import pandas as pd
from skbio import DistanceMatrix
from skbio.stats.distance import permanova

IMMATURE_ORDER = ["Chick", "HatchYearJuv", "Subadult"]


def load_metadata(path):
    md = pd.read_csv(path, sep="\t", dtype=str)
    md = md[md.iloc[:, 0] != "#q2:types"]
    md = md.set_index(md.columns[0])
    md.index = md.index.astype(str)
    for col in ["AgeClass", "Disease_vs_Trauma", "EcoSeason"]:
        if col not in md.columns:
            sys.exit(f"ERROR: metadata missing column '{col}'. Have: {list(md.columns)}")
    return md


def load_distance(dist_path, table_path, metric, samples):
    if dist_path:
        dm = pd.read_csv(dist_path, sep="\t", index_col=0)
        dm.index = dm.index.astype(str); dm.columns = dm.columns.astype(str)
        keep = [s for s in samples if s in dm.index]
        dm = dm.loc[keep, keep]
        return DistanceMatrix(dm.values, ids=list(dm.index))
    from skbio.diversity import beta_diversity
    tab = pd.read_csv(table_path, sep="\t", index_col=0, comment="#")
    if len(set(samples) & set(tab.index)) < len(set(samples) & set(tab.columns)):
        tab = tab.T
    keep = [s for s in samples if s in tab.index]
    tab = tab.loc[keep].apply(pd.to_numeric, errors="coerce").fillna(0)
    tab = tab.loc[:, tab.sum(axis=0) > 0]
    return beta_diversity(metric, tab.values, ids=list(tab.index))


def outlier_check(dm, md):
    ids = list(dm.ids)
    md = md.loc[[i for i in ids if i in md.index]]
    ids = list(md.index)
    D = pd.DataFrame(dm.filter(ids).data, index=ids, columns=ids)
    adults = md.index[md["AgeClass"] == "Adult"].tolist()
    if len(adults) < 3:
        print("  (too few adults for a reference distribution)"); return
    adult_ref = np.array([D.loc[a, [x for x in adults if x != a]].mean() for a in adults])
    p95 = np.percentile(adult_ref, 95)
    print(f"  Adult-to-adult mean distance: median={np.median(adult_ref):.3f}  95th pct={p95:.3f}")
    print(f"  {'Sample':<28}{'AgeClass':<14}{'mean dist to adults':>20}   outlier?")
    non_adult = md.index[md["AgeClass"] != "Adult"].tolist()
    for s in sorted(non_adult, key=lambda x: md.loc[x, "AgeClass"]):
        d = D.loc[s, adults].mean()
        flag = "  <-- OUTLIER (>adult 95th)" if d > p95 else ""
        print(f"  {s:<28}{md.loc[s,'AgeClass']:<14}{d:>20.3f}{flag}")


def scenarios(md):
    yield "all (N={n})", md.index.tolist()
    drop = []
    for tier in IMMATURE_ORDER:
        drop.append(tier)
        keep = md.index[~md["AgeClass"].isin(drop)].tolist()
        yield f"drop {'+'.join(drop)} (N={{n}})", keep
    keep = md.index[md["AgeClass"] == "Adult"].tolist()
    yield "adults only (N={n})", keep


def sensitivity(dm, md, grouping, perms=999):
    print(f"\n  PERMANOVA on '{grouping}'  ({perms} permutations)")
    print(f"  {'scenario':<32}{'N':>4}{'groups':>8}{'pseudo-F':>11}{'p':>9}")
    for label, keep in scenarios(md):
        sub = md.loc[[k for k in keep if k in dm.ids]]
        sub = sub[sub[grouping].notna() & (sub[grouping] != "None") & (sub[grouping] != "") & (sub[grouping] != "NA")]
        ids = sub.index.tolist()
        if sub[grouping].nunique() < 2 or len(ids) < 4:
            print(f"  {label.format(n=len(ids)):<32}{len(ids):>4}{'--':>8}{'skip':>11}{'':>9}"); continue
        d = dm.filter(ids)
        res = permanova(d, sub[grouping], permutations=perms)
        print(f"  {label.format(n=len(ids)):<32}{len(ids):>4}{sub[grouping].nunique():>8}"
              f"{res['test statistic']:>11.3f}{res['p-value']:>9.3f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--table")
    ap.add_argument("--distance")
    ap.add_argument("--metric", default="braycurtis")
    ap.add_argument("--permutations", type=int, default=999)
    a = ap.parse_args()
    if not (a.table or a.distance):
        sys.exit("Provide --table or --distance")

    md = load_metadata(a.metadata)
    dm = load_distance(a.distance, a.table, a.metric, md.index.tolist())
    md = md.loc[[i for i in md.index if i in dm.ids]]
    print(f"Samples with both community data + metadata: {len(md)}")
    print("AgeClass breakdown:", md["AgeClass"].value_counts().to_dict())

    print("\n=== (1) COMMUNITY OUTLIER CHECK ===")
    outlier_check(dm, md)

    print("\n=== (2) SENSITIVITY: does dropping immatures change the result? ===")
    for grouping in ["Disease_vs_Trauma", "EcoSeason"]:
        sensitivity(dm, md, grouping, a.permutations)

    print("\nRead-out:")
    print("  - Outliers in (1) are drop-on-community-grounds candidates.")
    print("  - If pseudo-F/p in (2) stay ~stable as tiers drop, inclusion is harmless;")
    print("    a tier that swings the stat is your evidence to exclude it.")


if __name__ == "__main__":
    main()
