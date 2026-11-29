#!/usr/bin/env python3
"""
build_dvt_metadata.py -- create a QIIME-ready 16S metadata file carrying DvT and
the COD evidence streams, keyed by the real 16S sample-ids (with #q2:types row).

Joins COD_evidence_streams.tsv (bare-TV keyed) onto an existing QIIME metadata
(metadata_16S_ageclass.tsv) by extracting TV from each sample-id. Preserves the
base file's ids + types row; appends DvT + stream columns.
"""
import argparse, re
import pandas as pd

def norm(s):
    m=re.search(r"TV\d{5,6}",str(s).upper()); return m.group(0) if m else None

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--base",required=True)
    ap.add_argument("--cod",required=True)
    ap.add_argument("--out",required=True)
    ap.add_argument("--cols",default="DvT,PI_Listed,18S_PI_Confirmed,Lesions_Listed,Sepsis_Listed,PB_Listed,COD_Listed",
                    help="which COD columns to carry over")
    a=ap.parse_args()

    base=pd.read_csv(a.base,sep="\t",dtype=str)
    idcol=base.columns[0]
    types_row=base[base[idcol]=="#q2:types"]
    data=base[base[idcol]!="#q2:types"].copy()
    data["_tv"]=data[idcol].map(norm)

    # skip any leading '#' comment lines in the COD table (the legend note)
    with open(a.cod) as fh:
        skip=0
        for line in fh:
            if line.startswith("#") and not line.startswith("#q2"): skip+=1
            else: break
    cod=pd.read_csv(a.cod,sep="\t",dtype=str,skiprows=skip)
    cod=cod[cod["TV"].astype(str).str.startswith("TV")].copy()
    cod["_tv"]=cod["TV"].map(norm)
    want=[c.strip() for c in a.cols.split(",") if c.strip() in cod.columns]
    cod_small=cod[["_tv"]+want].drop_duplicates("_tv")

    merged=data.merge(cod_small,on="_tv",how="left").drop(columns="_tv")

    tr=types_row.copy()
    for c in want:
        if c not in tr.columns: tr[c]="categorical"
    tr=tr.reindex(columns=merged.columns,fill_value="categorical")
    tr.iloc[0,0]="#q2:types"

    out=pd.concat([tr,merged],ignore_index=True)
    out.to_csv(a.out,sep="\t",index=False)

    n=len(merged); nd=merged["DvT"].notna().sum() if "DvT" in merged else 0
    print(f"wrote {a.out}: {n} samples, {nd} with DvT")
    if "DvT" in merged:
        print("DvT counts:", merged["DvT"].value_counts(dropna=False).to_dict())
    miss=merged[merged.get("DvT").isna()][idcol].tolist() if "DvT" in merged else []
    if miss: print("samples with NO DvT (check these):", miss)

if __name__=="__main__": main()
