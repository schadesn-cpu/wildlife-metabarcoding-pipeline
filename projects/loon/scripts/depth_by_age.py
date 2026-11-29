#!/usr/bin/env python3
"""
depth_by_age.py -- Which birds does rarefaction drop, and are they a particular
age class? Rarefaction excludes a sample iff its library size < sampling depth,
so this is answerable from per-sample read depth alone -- NO pipeline rerun.

Feed it the UNRAREFIED feature table (so every bird is present) plus the
age-annotated metadata; it reports, per depth threshold, exactly which birds
fall out and what AgeClass they are, and flags whether depth is confounded
with age.

Runs anywhere pandas is present (qiime2-amplicon-2024.5 is fine).

USAGE
-----
  # export the unrarefied table to TSV first, on ron:
  #   qiime tools export --input-path dada2/table_16S_noControls.qza \
  #       --output-path /tmp/tbl16S
  #   biom convert -i /tmp/tbl16S/feature-table.biom \
  #       -o /tmp/tbl16S/feature-table.tsv --to-tsv
  python depth_by_age.py \
      --table    /tmp/tbl16S/feature-table.tsv \
      --metadata metadata/metadata_16S_ageclass.tsv \
      --thresholds 8000,2000

  # or, if you already have a 2-col (sample<TAB>depth) file:
  python depth_by_age.py --depths depths.tsv --metadata ... 
"""
import argparse, re, sys
import numpy as np
import pandas as pd


def read_table_depths(path, meta_ids, strip):
    """Read a QIIME-exported feature-table.tsv (features x samples, or the
    transpose) and return a Series of per-sample total counts."""
    # QIIME's biom->tsv puts a '# Constructed from biom file' line first, then a
    # header row that starts with '#OTU ID'. Skip only the constructed line so the
    # real header (and its sample-id columns) survives -- do NOT use comment='#',
    # which would swallow the '#OTU ID' header row entirely.
    with open(path) as fh:
        first = fh.readline()
    skip = 1 if first.startswith("# Constructed") else 0
    tab = pd.read_csv(path, sep="\t", index_col=0, skiprows=skip)
    tab = tab.apply(pd.to_numeric, errors="coerce").fillna(0)
    # orient so columns = samples: pick the axis that matches metadata ids
    col_ids = {re.sub(strip, "", str(c)) for c in tab.columns}
    row_ids = {re.sub(strip, "", str(r)) for r in tab.index}
    if len(row_ids & meta_ids) > len(col_ids & meta_ids):
        tab = tab.T
    depth = tab.sum(axis=0)
    depth.index = [re.sub(strip, "", str(s)) for s in depth.index]
    return depth.groupby(level=0).sum()  # collapse if suffix strip merged any


def read_depths_file(path, strip):
    d = pd.read_csv(path, sep="\t", header=None, index_col=0).iloc[:, 0]
    d.index = [re.sub(strip, "", str(s)) for s in d.index]
    return d.groupby(level=0).sum()


def load_meta(path):
    md = pd.read_csv(path, sep="\t", dtype=str)
    md = md[md.iloc[:, 0] != "#q2:types"]
    md = md.set_index(md.columns[0])
    md.index = md.index.astype(str)
    return md


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", help="QIIME-exported feature-table.tsv (unrarefied)")
    ap.add_argument("--depths", help="alt: 2-col TSV of sampleid<TAB>depth")
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--thresholds", default="8000,2000",
                    help="comma list of rarefaction depths to test")
    ap.add_argument("--strip", default=r"_S\d+$",
                    help="regex suffix to strip from sample ids to match metadata")
    ap.add_argument("--ageclass-col", default="AgeClass")
    a = ap.parse_args()
    if not (a.table or a.depths):
        sys.exit("Provide --table (feature-table.tsv) or --depths (2-col tsv).")

    md = load_meta(a.metadata)
    if a.ageclass_col not in md.columns:
        sys.exit(f"metadata has no '{a.ageclass_col}'; cols: {list(md.columns)}")
    meta_ids = set(md.index)

    depth = (read_table_depths(a.table, meta_ids, a.strip) if a.table
             else read_depths_file(a.depths, a.strip))

    # align to metadata
    df = md.copy()
    df["depth"] = depth.reindex(df.index)
    n_missing = int(df["depth"].isna().sum())
    df = df.dropna(subset=["depth"]).copy()
    df["depth"] = df["depth"].astype(int)
    ac = a.ageclass_col

    print(f"Samples with both depth + metadata: {len(df)}"
          + (f"   ({n_missing} metadata rows had no depth match)" if n_missing else ""))
    print(f"Total AgeClass in metadata: {md[ac].value_counts().to_dict()}\n")

    # depth distribution by AgeClass -- the confound check
    print("=== depth distribution by AgeClass ===")
    g = df.groupby(ac)["depth"]
    summ = pd.DataFrame({"n": g.size(), "min": g.min(),
                         "median": g.median().astype(int), "max": g.max()})
    print(summ.sort_values("median").to_string())
    print()

    thresholds = [int(t) for t in a.thresholds.split(",") if t.strip()]
    for D in thresholds:
        kept = df[df["depth"] >= D]
        dropped = df[df["depth"] < D]
        print(f"=== rarefaction depth {D}: keep {len(kept)}/{len(df)}, "
              f"drop {len(dropped)} ===")
        keep_ac = kept[ac].value_counts().to_dict()
        drop_ac = dropped[ac].value_counts().to_dict()
        print(f"  KEPT by AgeClass:    {keep_ac}")
        print(f"  DROPPED by AgeClass: {drop_ac if drop_ac else '(none)'}")
        # spell out every non-adult that would be lost -- the actual question
        nonad_drop = dropped[dropped[ac] != "Adult"].sort_values("depth")
        if len(nonad_drop):
            print("  non-adult birds dropped:")
            for sid, row in nonad_drop.iterrows():
                print(f"    {sid:<28} {row[ac]:<14} depth={row['depth']}")
        else:
            print("  non-adult birds dropped: (none) -- immatures all survive this depth")
        print()

    # sorted roster so you can eyeball the low end
    print("=== all birds, shallowest first ===")
    show = df.sort_values("depth")[[ac, "depth"]]
    for sid, row in show.iterrows():
        print(f"  {sid:<28} {row[ac]:<14} {row['depth']:>8}")


if __name__ == "__main__":
    main()
