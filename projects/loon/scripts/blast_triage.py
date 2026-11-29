#!/usr/bin/env python3
"""blast_triage.py -- triage blast_all.tsv into parasite/prey/host/environmental,
detail parasite hits, and cross-check necropsy diagnoses vs 18S-BLAST."""
import argparse, re
import pandas as pd

def norm(s):
    m=re.search(r"TV\d{5,6}",str(s).upper()); return m.group(0) if m else None

PARASITE=['eimeria','isospora','cystoisospora','sarcocystis','coccidia','apicomplexa',
          'cryptosporidium','toxoplasma','plasmodium','haemoproteus','leucocytozoon',
          'cestoda','taenia','diphyllobothrium','schistocephalus','ligula','digenea',
          'trematoda','schistosoma','echinostoma','nematoda','contracaecum','anisakis',
          'capillaria','baruscapillaria','eustrongylides','acanthocephala','polymorphus',
          'corynosoma','trichomonas','histomonas','tetratrichomonas','giardia']
PREY=['teleostei','actinopteri','clupea','osmerus','perca','fish','salmon','crustacea',
      'malacostraca','amphipoda','copepoda','decapoda','insecta','arthropoda','mollusca',
      'bivalvia','gastropoda','annelida']
HOST=['gavia','aves','bird','mammalia','homo sapiens','vertebrata']

def bucket(name):
    n=str(name).lower()
    for k in PARASITE:
        if k in n: return "parasite"
    for k in PREY:
        if k in n: return "prey_diet"
    for k in HOST:
        if k in n: return "host"
    return "environmental_other"

def tier(pid):
    pid=float(pid)
    if pid>=97: return "species"
    if pid>=90: return "genus"
    if pid>=85: return "consistent_with"
    return "weak"

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--blast",required=True)
    ap.add_argument("--table",required=True)
    ap.add_argument("--tax",required=True)
    ap.add_argument("--cod",required=True)
    ap.add_argument("--min-reads",type=int,default=10)
    ap.add_argument("--outdir",default="analysis_DvT_2026-07-08/blast")
    a=ap.parse_args()

    cols=["qseqid","sseqid","pident","length","qcovhsp","evalue","bitscore","staxid","ssciname","stitle"]
    bl=pd.read_csv(a.blast,sep="\t",names=cols,dtype=str)
    for c in ["pident","qcovhsp","bitscore","evalue"]: bl[c]=pd.to_numeric(bl[c],errors="coerce")
    bl=bl[(bl["qcovhsp"]>85)&(bl["pident"]>85)]
    best=bl.sort_values("bitscore",ascending=False).drop_duplicates("qseqid").copy()
    best["bucket"]=best["stitle"].map(bucket)
    best["tier"]=best["pident"].map(tier)

    print("=== (A) TRIAGE: best-hit bucket for all ASVs with a hit ===")
    print(best["bucket"].value_counts().to_string())
    print(f"  (of 7465 ASVs; {7465-len(best)} had no hit >85/85)")

    with open(a.table) as fh:
        skip=1 if fh.readline().startswith("# Constructed") else 0
    tab=pd.read_csv(a.table,sep="\t",index_col=0,skiprows=skip)
    tab.columns=[norm(c) or str(c) for c in tab.columns]
    tab=tab.T.groupby(level=0).sum().T

    tax=pd.read_csv(a.tax,sep="\t",dtype=str); tcol=[c for c in tax.columns if c.lower() in("taxon","taxonomy")][0]
    tax=tax.set_index(tax.columns[0])[tcol]

    par=best[best["bucket"]=="parasite"].copy()
    prows=[]
    for _,r in par.iterrows():
        asv=r["qseqid"]
        if asv in tab.index:
            birds={b:int(tab.loc[asv,b]) for b in tab.columns if norm(b) and tab.loc[asv,b]>=a.min_reads}
        else: birds={}
        sp=r["ssciname"] if str(r["ssciname"]) not in ("N/A","nan","") else " ".join(str(r["stitle"]).split()[:2])
        prows.append({"asv":asv,"blast_species":sp,"pident":r["pident"],
                      "qcov":r["qcovhsp"],"tier":r["tier"],
                      "pr2_call":(tax.get(asv,"") or "").split(";")[-1],
                      "birds":";".join(f"{k}({v})" for k,v in sorted(birds.items(),key=lambda x:-x[1]))})
    par_df=pd.DataFrame(prows).sort_values("pident",ascending=False)
    par_df.to_csv(f"{a.outdir}/parasite_hits.tsv",sep="\t",index=False)
    print(f"\n=== (B) PARASITE ASVs: {len(par_df)} (written to parasite_hits.tsv) ===")
    print(par_df[["blast_species","pident","tier","birds"]].head(40).to_string(index=False))

    raw=open(a.cod).read().splitlines()
    start=next(i for i,l in enumerate(raw) if l.split("\t")[0]=="TV")
    cod=pd.read_csv(a.cod,sep="\t",dtype=str,skiprows=start).fillna("")
    bird_par={}
    for _,r in par_df.iterrows():
        for tok in str(r["birds"]).split(";"):
            m=norm(tok)
            if m: bird_par.setdefault(m,[]).append((r["blast_species"],r["pident"],r["tier"]))
    print("\n=== (C) DIAGNOSIS CROSS-CHECK (necropsy PI vs 18S-BLAST) ===")
    for _,row in cod.iterrows():
        tv=norm(row["TV"]); pi=row.get("PI_Listed","").strip()
        if not pi: continue
        hits=bird_par.get(tv,[])
        hitstr="; ".join(f"{s}({p}%,{t})" for s,p,t in hits) if hits else "— none —"
        print(f"  {tv}: necropsy='{pi}'  | 18S-BLAST: {hitstr}")

if __name__=="__main__": main()
