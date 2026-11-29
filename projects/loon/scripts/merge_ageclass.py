#!/usr/bin/env python3
"""
merge_ageclass.py -- add AgeClass (+ optional COD/Sex) from the TV-keyed expanded
metadata onto your sample-id-keyed QIIME metadata, joining on TV number.
"""
import argparse, re, sys
import pandas as pd

TVPAT = re.compile(r"^TV\d{5,6}$", re.I)


def find_tv_col(df, override):
    if override:
        return override
    for c in df.columns:
        if c.strip().lower() in ("tv", "tv#", "tv_id", "tufts", "tufts_id", "tuftsid"):
            return c
    for c in df.columns:
        vals = df[c].dropna().astype(str).str.strip()
        if len(vals) and (vals.str.match(TVPAT).mean() > 0.6):
            return c
    sys.exit("Could not auto-detect a TV column; pass --tv-col NAME. "
             f"Columns: {list(df.columns)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qiime", required=True)
    ap.add_argument("--expanded", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tv-col")
    ap.add_argument("--add", default="AgeClass,Disease_vs_Trauma,EcoSeason,Sex")
    a = ap.parse_args()

    raw = pd.read_csv(a.qiime, sep="\t", dtype=str, keep_default_na=False)
    types_row = None
    if len(raw) and str(raw.iloc[0, 0]).strip() == "#q2:types":
        types_row = raw.iloc[0].copy()
        md = raw.iloc[1:].copy()
    else:
        md = raw.copy()
    sid = md.columns[0]

    tv_col = find_tv_col(md, a.tv_col)
    md["_tvkey"] = md[tv_col].astype(str).str.strip().str.upper()

    exp = pd.read_excel(a.expanded, dtype=str)
    exp.columns = [c.strip() for c in exp.columns]
    exp = exp.rename(columns={"Disease vs Trauma": "Disease_vs_Trauma"})
    if "TV" not in exp.columns:
        sys.exit(f"No 'TV' column in {a.expanded}; columns: {list(exp.columns)}")
    exp["_tvkey"] = exp["TV"].astype(str).str.strip().str.upper()

    add_cols = [c for c in a.add.split(",") if c.strip()]
    missing = [c for c in add_cols if c not in exp.columns]
    if missing:
        print(f"WARNING: expanded sheet lacks {missing}; skipping those.")
        add_cols = [c for c in add_cols if c in exp.columns]

    merged = md.merge(exp[["_tvkey"] + add_cols], on="_tvkey", how="left").drop(columns="_tvkey")
    for c in add_cols:
        merged[c] = merged[c].fillna("NA")

    if types_row is not None:
        new_types = types_row.to_dict()
        for c in add_cols:
            new_types[c] = "categorical"
        out = pd.concat([pd.DataFrame([new_types])[merged.columns], merged], ignore_index=True)
    else:
        out = merged
    out.to_csv(a.out, sep="\t", index=False)

    unmatched = merged[merged[add_cols[0]] == "NA"][sid].tolist() if add_cols else []
    print(f"Wrote {a.out}  ({len(merged)} samples, joined on '{tv_col}')")
    print(f"Added columns: {add_cols}")
    if unmatched:
        print(f"NO TV match for {len(unmatched)} sample(s): {unmatched}")
    else:
        print("All samples matched a TV.")


if __name__ == "__main__":
    main()
