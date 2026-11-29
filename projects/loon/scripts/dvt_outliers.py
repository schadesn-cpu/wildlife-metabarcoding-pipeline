#!/usr/bin/env python3
"""dvt_outliers.py -- PERMANOVA + PERMDISP + per-bird centroid-outlier flag,
per beta-diversity metric, for the Disease-vs-Trauma axis."""
import argparse, re
import numpy as np, pandas as pd
from skbio import DistanceMatrix
from skbio.stats.distance import permanova, permdisp
from skbio.stats.ordination import pcoa

def norm(s):
    m=re.search(r"TV\d{5,6}",str(s).upper()); return m.group(0) if m else str(s)

def load_meta(p, gcol):
    md=pd.read_csv(p,sep="\t",dtype=str)
    md=md[md.iloc[:,0]!="#q2:types"]
    md["_id"]=md.iloc[:,0].astype(str)
    return md.set_index("_id"), gcol

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--dm",action="append",required=True,help="LABEL:path")
    ap.add_argument("--metadata",required=True)
    ap.add_argument("--group-col",default="DvT")
    ap.add_argument("--z",type=float,default=2.0)
    ap.add_argument("--out-prefix",default="analysis_DvT_2026-07-08/outliers/dvt_outlier")
    a=ap.parse_args()
    md,gcol=load_meta(a.metadata,a.group_col)
    if gcol not in md.columns:
        raise SystemExit(f"'{gcol}' not in metadata cols: {list(md.columns)}")

    summary=[]
    for spec in a.dm:
        label,path=spec.split(":",1)
        dm=DistanceMatrix.read(path)
        ids=[i for i in dm.ids if i in md.index]
        dm=dm.filter(ids)
        grp=md.loc[ids,gcol]
        pn=permanova(dm,grp,permutations=999)
        try: pd_=permdisp(dm,grp,permutations=999)
        except Exception: pd_=None
        ord_=pcoa(dm,number_of_dimensions=min(5,len(ids)-1))
        coords=ord_.samples.loc[ids]
        coords.insert(0,gcol,grp.values)
        cent=coords.groupby(gcol).mean(numeric_only=True)
        d2c=[]
        for sid in ids:
            g=grp.loc[sid]; v=coords.loc[sid,coords.columns[1:]].astype(float).values
            d2c.append(np.sqrt(((v-cent.loc[g].values)**2).sum()))
        res=pd.DataFrame({"sample":ids,gcol:grp.values,"dist_to_centroid":d2c})
        res["tv"]=res["sample"].map(norm)
        res["z_in_group"]=res.groupby(gcol)["dist_to_centroid"].transform(
            lambda s:(s-s.mean())/s.std(ddof=0) if s.std(ddof=0)>0 else s*0)
        res["OUTLIER"]=res["z_in_group"].abs()>=a.z
        res=res.sort_values("z_in_group",ascending=False)
        res.to_csv(f"{a.out_prefix}_{label}_dist.tsv",sep="\t",index=False)
        coords.to_csv(f"{a.out_prefix}_{label}_pcoa.tsv",sep="\t")
        print(f"\n===== {label}  (n={len(ids)}) =====")
        print(f"  PERMANOVA: pseudo-F={pn['test statistic']:.3f}  p={pn['p-value']:.4f}")
        if pd_ is not None:
            print(f"  PERMDISP : F={pd_['test statistic']:.3f}  p={pd_['p-value']:.4f}"
                  + ("   <-- dispersion differs" if pd_['p-value']<0.05 else ""))
        outs=res[res.OUTLIER]
        print(f"  outliers (|z|>={a.z}): {len(outs)}")
        for _,r in outs.iterrows():
            print(f"    {r['tv']:9s} {r[gcol]:8s} d2c={r['dist_to_centroid']:.3f} z={r['z_in_group']:+.2f}")
        summary.append((label,pn['p-value'],pd_['p-value'] if pd_ is not None else np.nan,";".join(outs["tv"])))
    print("\n===== cross-metric summary =====")
    print(f"{'metric':<14}{'PERMANOVA_p':<13}{'PERMDISP_p':<12}outliers")
    for lab,pp,dp,ol in summary:
        print(f"{lab:<14}{pp:<13.4f}{dp:<12.4f}{ol}")

if __name__=="__main__": main()
