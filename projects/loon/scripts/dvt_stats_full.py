#!/usr/bin/env python3
"""
dvt_stats_full.py -- full PERMANOVA reporting bundle for the DvT axis:
per metric reports pseudo-F, R2, raw p, FDR-corrected q (BH across the metrics
as a family), and PERMDISP p. Matches microbiome-paper conventions.
"""
import argparse, re
import numpy as np, pandas as pd
from skbio import DistanceMatrix
from skbio.stats.distance import permanova, permdisp

def norm(s):
    m=re.search(r"TV\d{5,6}",str(s).upper()); return m.group(0) if m else str(s)

def r2_from_dm(dm, grp):
    # one-way PERMANOVA R2 = SS_among / SS_total (Anderson 2001)
    ids=list(dm.ids); D=dm.data; n=len(ids)
    SS_total = (D**2).sum() / (2*n)
    ss_within=0.0
    for g in pd.unique(grp):
        members=[i for i,s in enumerate(ids) if grp.iloc[i]==g]
        ng=len(members)
        if ng<2: continue
        sub=D[np.ix_(members,members)]
        ss_within += (sub**2).sum() / (2*ng)
    return (SS_total - ss_within) / SS_total

def bh(pvals):
    p=np.asarray(pvals,float); n=len(p); order=p.argsort()
    q=np.empty(n); prev=1.0
    for rank,idx in enumerate(order[::-1]):
        i=n-rank
        val=min(prev, p[idx]*n/i); prev=val; q[idx]=val
    return q

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--dm",action="append",required=True)
    ap.add_argument("--metadata",required=True)
    ap.add_argument("--group-col",default="DvT")
    ap.add_argument("--perms",type=int,default=999)
    a=ap.parse_args()
    md=pd.read_csv(a.metadata,sep="\t",dtype=str)
    md=md[md.iloc[:,0]!="#q2:types"].set_index(md.columns[0])
    gcol=a.group_col

    rows=[]
    for spec in a.dm:
        label,path=spec.split(":",1)
        dm=DistanceMatrix.read(path)
        ids=[i for i in dm.ids if i in md.index]
        dm=dm.filter(ids); grp=md.loc[ids,gcol]
        pn=permanova(dm,grp,permutations=a.perms)
        try: disp=permdisp(dm,grp,permutations=a.perms)['p-value']
        except Exception: disp=np.nan
        rows.append({"metric":label,"n":len(ids),
                     "pseudoF":pn['test statistic'],
                     "R2":r2_from_dm(dm,grp),
                     "p":pn['p-value'],"permdisp_p":disp})
    df=pd.DataFrame(rows)
    df["q_BH"]=bh(df["p"].values)
    df=df[["metric","n","pseudoF","R2","p","q_BH","permdisp_p"]]
    pd.set_option("display.width",160)
    print(df.to_string(index=False,
        formatters={"pseudoF":"{:.3f}".format,"R2":"{:.3f}".format,
                    "p":"{:.4f}".format,"q_BH":"{:.4f}".format,"permdisp_p":"{:.4f}".format}))
    df.to_csv("analysis_DvT_2026-07-08/outliers/dvt_stats_full_n31.tsv",sep="\t",index=False)
    print("\nwrote analysis_DvT_2026-07-08/outliers/dvt_stats_full_n31.tsv")
    print("q_BH = Benjamini-Hochberg FDR across the metrics as a family")

if __name__=="__main__": main()
