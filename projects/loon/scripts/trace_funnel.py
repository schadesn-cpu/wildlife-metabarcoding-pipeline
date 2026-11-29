#!/usr/bin/env python3
"""
trace_funnel.py -- where does each bird drop out of the 16S pipeline, and does
age predict it? Joins per-stage read counts onto AgeClass by sample id, so you
can see exactly which birds vanish before the feature table and whether they're
a particular age class.

Stages (give whichever you have; --metadata required):
  --demux        per-sample-fastq-counts.tsv   (from demux_16S.qzv)
  --dada2-stats  stats.tsv                      (exported from stats_16S.qza)
  --table        feature-table.tsv              (final per-sample depth)
  --metadata     metadata_16S_ageclass.tsv      (must carry AgeClass)

Get the inputs on ron:
  qiime tools extract --input-path qiime2/imported/demux_16S.qzv \
      --output-path /tmp/demux_x
  find /tmp/demux_x -name per-sample-fastq-counts.tsv        # -> pass to --demux
  qiime tools export  --input-path qiime2/dada2/stats_16S.qza \
      --output-path /tmp/dada2_stats                         # -> /tmp/dada2_stats/stats.tsv
"""
import argparse, re, sys
import pandas as pd

STRIP = r"_S\d+$"


def norm(s):
    return re.sub(STRIP, "", str(s)).strip().upper()


def load_meta(path):
    md = pd.read_csv(path, sep="\t", dtype=str)
    md = md[md.iloc[:, 0] != "#q2:types"].copy()
    md["_k"] = md.iloc[:, 0].map(norm)
    if "AgeClass" not in md.columns:
        sys.exit(f"metadata has no AgeClass; cols: {list(md.columns)}")
    return md.set_index("_k")


def load_demux(path):
    df = pd.read_csv(path, sep="\t")
    idcol = df.columns[0]
    # pick a forward/count column, else first numeric
    cnt = next((c for c in df.columns if "forward" in c.lower()), None)
    if cnt is None:
        num = df.drop(columns=[idcol]).apply(pd.to_numeric, errors="coerce")
        cnt = num.sum().idxmax()
    out = pd.DataFrame({"_k": df[idcol].map(norm),
                        "demux": pd.to_numeric(df[cnt], errors="coerce")})
    return out.groupby("_k")["demux"].sum()


def load_stats(path):
    df = pd.read_csv(path, sep="\t")
    df = df[df.iloc[:, 0] != "#q2:types"].copy()
    idcol = df.columns[0]
    want = {"input": "input", "filtered": "filtered",
            "merged": "merged", "non-chimeric": "nonchimeric"}
    cols = {}
    for raw, nice in want.items():
        hit = next((c for c in df.columns if c.strip().lower() == raw), None)
        if hit:
            cols[nice] = pd.to_numeric(df[hit], errors="coerce")
    out = pd.DataFrame(cols)
    out["_k"] = df[idcol].map(norm)
    return out.groupby("_k").sum()


def load_table_depth(path):
    with open(path) as fh:
        skip = 1 if fh.readline().startswith("# Constructed") else 0
    tab = pd.read_csv(path, sep="\t", index_col=0, skiprows=skip)
    tab = tab.apply(pd.to_numeric, errors="coerce").fillna(0)
    dep = tab.sum(axis=0)
    dep.index = [norm(s) for s in dep.index]
    return dep.groupby(level=0).sum().rename("table_depth")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--demux")
    ap.add_argument("--dada2-stats", dest="stats")
    ap.add_argument("--table")
    a = ap.parse_args()

    md = load_meta(a.metadata)
    F = pd.DataFrame(index=md.index)
    F["AgeClass"] = md["AgeClass"]
    stage_cols = []
    if a.demux:
        F = F.join(load_demux(a.demux)); stage_cols.append("demux")
    if a.stats:
        F = F.join(load_stats(a.stats)); stage_cols += ["input", "filtered", "merged", "nonchimeric"]
    if a.table:
        F = F.join(load_table_depth(a.table)); stage_cols.append("table_depth")
    stage_cols = [c for c in stage_cols if c in F.columns]
    if not stage_cols:
        sys.exit("Give at least one of --demux / --dada2-stats / --table")

    # classify where each bird ends up
    def status(r):
        if a.demux and (pd.isna(r.get("demux")) or r.get("demux", 0) == 0):
            return "NEVER SEQUENCED (absent/0 at demux)"
        if a.table and (pd.isna(r.get("table_depth")) or r.get("table_depth", 0) == 0):
            if a.stats and pd.notna(r.get("nonchimeric")) and r.get("nonchimeric", 0) > 0:
                return "in DADA2 but filtered out of final table"
            return "LOST at DADA2 denoise (0 reads survived)"
        return "survived to table"
    F["status"] = F.apply(status, axis=1)

    order = {"Chick": 0, "HatchYearJuv": 1, "Subadult": 2, "Ambiguous": 3, "Adult": 4}
    F = F.sort_values(by=["AgeClass", stage_cols[-1]],
                      key=lambda s: s.map(order) if s.name == "AgeClass" else s,
                      na_position="first")

    print(f"Stages present: {stage_cols}\n")
    hdr = f"{'sample':<26}{'AgeClass':<13}" + "".join(f"{c:>12}" for c in stage_cols) + "  status"
    print(hdr); print("-" * len(hdr))
    for k, r in F.iterrows():
        vals = "".join(f"{('' if pd.isna(r[c]) else int(r[c])):>12}" for c in stage_cols)
        print(f"{k:<26}{str(r['AgeClass']):<13}{vals}  {r['status']}")

    print("\n=== losses by stage x AgeClass ===")
    lost = F[F["status"] != "survived to table"]
    if len(lost):
        print(pd.crosstab(lost["AgeClass"], lost["status"]).to_string())
    else:
        print("  none -- every metadata bird reached the final table")

    print("\n=== summary ===")
    print(f"  metadata birds:        {len(F)}")
    for c in stage_cols:
        present = int((F[c].fillna(0) > 0).sum())
        print(f"  present at {c:<12} {present}")
    imm = F[F['AgeClass'].isin(['Chick','HatchYearJuv','Subadult'])]
    imm_lost = imm[imm['status'] != 'survived to table']
    print(f"  immatures lost pre-table: {len(imm_lost)} / {len(imm)}"
          + (f"  -> {list(imm_lost.index)}" if len(imm_lost) else ""))


if __name__ == "__main__":
    main()
