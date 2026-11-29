#!/usr/bin/env python3
"""render_s4_rarefaction.py — Figure S4: clean Shannon rarefaction from the DvT qzv."""
from __future__ import annotations
import argparse, zipfile, tempfile, os, re, glob
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib as mpl

WONG = {"Diseased": "#D55E00", "Trauma": "#56B4E9", "Marine": "#CC79A7"}
MARK = {"Diseased": "o", "Trauma": "s", "Marine": "^"}

def read_shannon_csv(qzv):
    with tempfile.TemporaryDirectory() as d:
        zipfile.ZipFile(qzv).extractall(d)
        hits = glob.glob(os.path.join(d,"*","data","shannon.csv")) or \
               glob.glob(os.path.join(d,"**","shannon.csv"), recursive=True)
        if not hits: raise FileNotFoundError(f"no shannon.csv in {qzv}")
        return pd.read_csv(hits[0])

def tidy(df):
    gcol = next((c for c in ("Group","group") if c in df.columns), None)
    if gcol is None: raise ValueError(f"no Group column; {list(df.columns)}")
    recs=[]
    for c in [c for c in df.columns if c.startswith("depth-")]:
        m=re.match(r"depth-(\d+)_iter-(\d+)", c)
        if not m: continue
        depth=int(m.group(1))
        sub=df[[gcol,c]].dropna()
        for _,row in sub.iterrows(): recs.append((depth,row[gcol],float(row[c])))
    return pd.DataFrame(recs, columns=["depth","Group","shannon"]), gcol

def summarise(long):
    g=long.groupby(["Group","depth"])["shannon"]
    out=g.agg(["mean","std","count"]).reset_index()
    out["ci"]=1.96*out["std"]/np.sqrt(out["count"].clip(lower=1))
    return out

def plot(summary,paths,show_title,n_assessed):
    mpl.rcParams.update({"font.family":"sans-serif","font.size":11,"axes.labelsize":12})
    fig,ax=plt.subplots(figsize=(7.0,5.0))
    for grp in [g for g in ["Diseased","Trauma","Marine"] if g in summary["Group"].unique()]:
        s=summary[summary.Group==grp].sort_values("depth"); c=WONG.get(grp,"#333")
        ax.plot(s.depth,s["mean"],marker=MARK.get(grp,"o"),color=c,lw=1.6,ms=5,label=grp,zorder=3)
        ax.fill_between(s.depth,s["mean"]-s["ci"],s["mean"]+s["ci"],color=c,alpha=0.18,zorder=2)
    ax.set_xlabel("Sequencing depth (reads)"); ax.set_ylabel("Shannon diversity")
    ax.grid(True,alpha=0.4,ls="--",lw=0.4)
    for sp in ("top","right"): ax.spines[sp].set_visible(False)
    ax.legend(frameon=False,loc="lower right")
    if show_title:
        ax.set_title(f"Alpha rarefaction (Shannon) — DvT cohort "
                     f"({n_assessed} assessed; 26 retained at depth 8000)",fontweight="bold",pad=12)
    fig.tight_layout()
    for p in paths: fig.savefig(p,dpi=300,bbox_inches="tight",facecolor="white")

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--qzv",required=True)
    ap.add_argument("--outdir-manuscript",required=True)
    ap.add_argument("--outdir-annotated",required=True)
    ap.add_argument("--stem",default="16S_DvT_alpha_rarefaction")
    a=ap.parse_args()
    df=read_shannon_csv(a.qzv); long,gcol=tidy(df); n=df.shape[0]; summ=summarise(long)
    print(f"groups: {sorted(long.Group.unique())} | samples: {n}")
    print(df[gcol].value_counts().to_string())
    os.makedirs(a.outdir_manuscript,exist_ok=True); os.makedirs(a.outdir_annotated,exist_ok=True)
    plot(summ,[os.path.join(a.outdir_manuscript,f"{a.stem}.{e}") for e in ("png","svg","pdf")],False,n)
    plot(summ,[os.path.join(a.outdir_annotated,f"{a.stem}_annotated.{e}") for e in ("png","svg","pdf")],True,n)
    print(f"wrote {a.stem}.[png|svg|pdf] to manuscript + annotated")

if __name__=="__main__": main()
