#!/usr/bin/env python3
"""dvt_subanalyses.py -- ANOSIM, within-Breeding DvT PERMANOVA, and Season x DvT
balance at n=31. (Additive PERMANOVA is done separately in R/vegan to match the
manuscript's adonis2 methods.)"""
import argparse, re
import numpy as np, pandas as pd
from skbio import DistanceMatrix
from skbio.stats.distance import anosim, permanova
from scipy.stats import chi2_contingency

def r2_oneway(dm, grp):
    ids=list(dm.ids); D=dm.data; n=len(ids)
    SSt=(D**2).sum()/(2*n); ssw=0.0
    for g in pd.unique(grp):
        m=[i for i,s in enumerate(ids) if grp.iloc[i]==g]; ng=len(m)
        if ng<2: continue
        ssw += (D[np.ix_(m,m)]**2).sum()/(2*ng)
    return (SSt-ssw)/SSt

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--dm",required=True,help="LABEL:path")
    ap.add_argument("--metadata",required=True)
    ap.add_argument("--group-col",default="DvT")
    ap.add_argument("--season-col",default="EcoSeason")
    ap.add_argument("--breeding-val",default="Breeding")
    ap.add_argument("--perms",type=int,default=999)
    a=ap.parse_args()
    label,path=a.dm.split(":",1)
    md=pd.read_csv(a.metadata,sep="\t",dtype=str)
    md=md[md.iloc[:,0]!="#q2:types"].set_index(md.columns[0])
    dm=DistanceMatrix.read(path)
    ids=[i for i in dm.ids if i in md.index]; dm=dm.filter(ids)
    grp=md.loc[ids,a.group_col]
    print(f"=== DvT sub-analyses on {label} (n={len(ids)}) ===\n")
    an=anosim(dm,grp,permutations=a.perms)
    print(f"(1) ANOSIM: R={an['test statistic']:.3f}  p={an['p-value']:.4f}")
    scol=a.season_col
    if scol in md.columns:
        bids=[i for i in ids if md.loc[i,scol]==a.breeding_val]
        if len(bids)>=6:
            bdm=dm.filter(bids); bgrp=md.loc[bids,a.group_col]
            bp=permanova(bdm,bgrp,permutations=a.perms)
            print(f"(3) within-Breeding DvT (n={len(bids)}): pseudo-F={bp['test statistic']:.3f} "
                  f"R2={r2_oneway(bdm,bgrp):.3f} p={bp['p-value']:.4f} [{bgrp.value_counts().to_dict()}]")
        else:
            print(f"(3) within-Breeding: too few birds ({len(bids)})")
        ct=pd.crosstab(md.loc[ids,a.group_col],md.loc[ids,scol])
        print("(4) Season x DvT balance:"); print(ct.to_string())
        chi2,p,dof,_=chi2_contingency(ct)
        print(f"    chi-square p={p:.4f}")
    else:
        print(f"no '{scol}' column")

if __name__=="__main__": main()
