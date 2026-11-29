#!/usr/bin/env python3
"""
host_check.py -- quantify host (Gavia/Aves) contamination in a marker's table.
Reads a BLAST output (already run vs nt) + the feature table, classifies each ASV's
best hit as host / fish / bacterial / parasite / other, and reports read-weighted
contamination. Does NOT remove anything -- diagnostic only (host-checks-first phase).

Usage: python3 host_check.py --blast X.tsv --table Y.tsv --marker MiFish
BLAST outfmt must be: qseqid pident length qcovhsp evalue bitscore staxid ssciname stitle
"""
import argparse, pandas as pd

HOST=['gavia','aves','bird','anseriformes','passeri','accipitr']
FISH=['actinopteri','teleostei','fish','clupea','alosa','perca','micropterus',
      'salvelinus','gasterosteus','ammodytes','brevoortia','urophycis','morone',
      'lepomis','notemigonus','faxonius','cottus','myoxocephalus','pholis',
      'merluccius','paralichthys','menidia','leiostomus','prionotus','trachurus',
      'cyprin','osmerus','esox','catostomus','rhinichthys','semotilus','ameiurus',
      'pseudopleuronectes','centropristis','tautoga','fundulus','anchoa','pleuronect']
BACT=['bacteria','proteobacteria','firmicutes','bacteroidota','clostridium',
      'pseudomonas','escherichia','helicobacter','dickeya','uncultured bacterium']
PARA=['cestoda','trematoda','digenea','nematoda','eimeria','isospora','schistocephalus',
      'apicomplexa','plasmodium','acanthocephala','parorchites','hymenolepis']

def classify(title):
    t=str(title).lower()
    for k in HOST:
        if k in t: return "HOST"
    for k in BACT:
        if k in t: return "bacterial"
    for k in PARA:
        if k in t: return "parasite"
    for k in FISH:
        if k in t: return "fish_prey"
    return "other"

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--blast",required=True)
    ap.add_argument("--table",required=True)
    ap.add_argument("--marker",required=True)
    ap.add_argument("--skiprows",type=int,default=1,help="header rows to skip in feature-table.tsv")
    ap.add_argument("--out",default=None)
    a=ap.parse_args()
    cols=["qseqid","pident","length","qcovhsp","evalue","bitscore","staxid","ssciname","stitle"]
    bl=pd.read_csv(a.blast,sep="\t",names=cols,dtype=str)
    bl["pident"]=pd.to_numeric(bl["pident"],errors="coerce")
    bl["bitscore"]=pd.to_numeric(bl["bitscore"],errors="coerce")
    best=bl.sort_values("bitscore",ascending=False).drop_duplicates("qseqid").copy()
    best["class"]=best["stitle"].map(classify)

    # auto-detect how many leading comment lines to skip
    with open(a.table) as fh:
        skip=0
        for line in fh:
            if line.startswith("# "): skip+=1
            else: break
    ft=pd.read_csv(a.table,sep="\t",skiprows=skip,index_col=0)
    # coerce to numeric in case of stray strings
    ft=ft.apply(pd.to_numeric,errors="coerce").fillna(0)
    reads=ft.sum(axis=1)
    best["reads"]=best["qseqid"].map(reads).fillna(0)
    tot=reads.sum()

    print(f"=== {a.marker} host-check (read-weighted) ===")
    summ=best.groupby("class")["reads"].agg(["sum","count"]).sort_values("sum",ascending=False)
    for cls,row in summ.iterrows():
        print(f"  {cls:12s} {int(row['sum']):>10,} reads ({100*row['sum']/tot:5.1f}%)  in {int(row['count'])} ASVs")
    print(f"  TOTAL classified: {int(best['reads'].sum()):,} of {int(tot):,} table reads")
    host=best[best['class']=='HOST']
    print(f"\n  >>> HOST = {int(host['reads'].sum()):,} reads ({100*host['reads'].sum()/tot:.1f}%) in {len(host)} ASVs <<<")
    # write host ASV id list for the later removal step
    outp=a.out or f"host_asvs_{a.marker}.txt"
    host["qseqid"].to_csv(outp,index=False,header=False)
    print(f"  host ASV IDs -> {outp}")

if __name__=="__main__": main()
