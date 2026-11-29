#!/usr/bin/env python3
"""
build_confirm_table_v2.py -- clean per-bird 18S parasite confirmation table.
Fixes over v1: (1) widened cestode genus mapping (incl. Parorchites/tetrabothriid),
(2) per-bird ABUNDANCE FILTER (>=min_reads AND >=min_pct of bird's 18S) to drop
index-hop spillover and failed-library artifacts, (3) tetrabothriid cestode included.

Outputs a table: TV | necropsy_dx | BLAST_label | pident | reads | pct_of_bird | verdict
"""
import argparse, re
import pandas as pd

def norm(s):
    m=re.search(r"TV\d{5,6}",str(s).upper()); return m.group(0) if m else None

def genus(name):
    return str(name).split()[0] if str(name).split() else str(name)

# necropsy term -> acceptable BLAST genera/keywords that would CONFIRM it
DIAG={
 'coccidia':['eimeria','isospora','choleoeimeria','atoxoplasma','cystoisospora'],
 'malaria':['plasmodium','haemoproteus','leucocytozoon'],
 'cestoda':['schistocephalus','parorchites','diphyllobothrium','ligula','hymenolepis',
            'tetrabothri','zygobothrium','eucestoda','cestoda'],
 'trematoda':['echinochasmus','apophallus','maritrema','paragonimus','cotylurus',
              'hysteromorpha','choanocotyle','digenea','trematoda','schistosoma'],
 'schistosoma':['schistosoma','schistocephalus'],  # necropsy sometimes conflates
}
# 18S is NOT expected to detect these (tissue/fungal/viral):
BLIND=['nematoda','acanthocephala','aspergillus','avipox','sarcocystis']

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--blast",default="analysis_DvT_2026-07-08/blast/blast_all.tsv")
    ap.add_argument("--table",default="/tmp/e18/ft.tsv")
    ap.add_argument("--cod",default="metadata/COD_evidence_streams.tsv")
    ap.add_argument("--min-reads",type=int,default=100)
    ap.add_argument("--min-pct",type=float,default=1.0)
    ap.add_argument("--out",default="analysis_DvT_2026-07-08/blast/diagnosis_confirmation_table_v2.tsv")
    a=ap.parse_args()

    cols=["qseqid","sseqid","pident","length","qcovhsp","evalue","bitscore","staxid","ssciname","stitle"]
    bl=pd.read_csv(a.blast,sep="\t",names=cols,dtype=str)
    bl["pident"]=pd.to_numeric(bl["pident"],errors="coerce")
    bl["bitscore"]=pd.to_numeric(bl["bitscore"],errors="coerce")
    bl["qcovhsp"]=pd.to_numeric(bl["qcovhsp"],errors="coerce")
    bl=bl[(bl["qcovhsp"]>85)&(bl["pident"]>85)]
    best=bl.sort_values("bitscore",ascending=False).drop_duplicates("qseqid").set_index("qseqid")

    tab=pd.read_csv(a.table,sep="\t",index_col=0,skiprows=1)
    tot=tab.sum(axis=0)  # per-sample total reads

    # for each ASV with a parasite-ish hit, record per-bird reads passing the abundance filter
    def is_parasite(title):
        t=str(title).lower()
        for lst in DIAG.values():
            if any(k in t for k in lst): return True
        return False

    # build per-bird detections: {tv: [(genus_label, pident, reads, pct), ...]}
    det={}
    for asv,row in best.iterrows():
        if asv not in tab.index: continue
        if not is_parasite(row["stitle"]): continue
        g=genus(row["stitle"])
        pid=row["pident"]
        for c in tab.columns:
            reads=int(tab.loc[asv,c])
            if reads<=0: continue
            pct=100*reads/tot[c] if tot[c]>0 else 0
            if reads>=a.min_reads and pct>=a.min_pct:
                tv=norm(c)
                det.setdefault(tv,{})
                # keep best (highest reads) per genus
                key=g.lower()
                if key not in det[tv] or reads>det[tv][key][2]:
                    det[tv][key]=(g,pid,reads,pct)

    # necropsy
    raw=open(a.cod).read().splitlines()
    start=next(i for i,l in enumerate(raw) if l.split("\t")[0]=="TV")
    cod=pd.read_csv(a.cod,sep="\t",dtype=str,skiprows=start).fillna("")

    rows=[]
    pi_birds=set()
    for _,rr in cod.iterrows():
        tv=norm(rr["TV"]); pi=rr.get("PI_Listed","").strip()
        if pi: pi_birds.add(tv)
        if not pi: continue
        for diag in [d.strip() for d in re.split(r"[;,]",pi) if d.strip()]:
            dl=diag.lower().split("(")[0].strip()
            accept=DIAG.get(dl,[dl])
            hits=det.get(tv,{})
            match=[(g,p,r,pc) for k,(g,p,r,pc) in hits.items() if any(acc in k for acc in accept)]
            if match:
                g,p,r,pc=max(match,key=lambda x:x[2])
                tier="species" if p>=97 else ("genus" if p>=90 else "consistent")
                rows.append((tv,diag,f"{g} ({tier})",f"{p:.1f}",r,f"{pc:.1f}%",f"confirmed-{tier}"))
            else:
                if any(b in dl for b in BLIND):
                    v="no-support-expected(18S-blind)"
                elif dl in ('parasitism','parasitism(generic)','') or 'generic' in dl:
                    v="no-support(generic)"
                else:
                    v="no-support-unexpected"
                rows.append((tv,diag,"—","—","—","—",v))

    # subclinical: passing-filter detections in birds w/ no necropsy PI
    for tv,hits in det.items():
        if tv in pi_birds: continue
        for k,(g,p,r,pc) in hits.items():
            tier="species" if p>=97 else ("genus" if p>=90 else "consistent")
            rows.append((tv,"(none listed)",f"{g} ({tier})",f"{p:.1f}",r,f"{pc:.1f}%",f"subclinical-{tier}"))

    df=pd.DataFrame(rows,columns=["TV","necropsy_dx","BLAST_label","pident","reads","pct_of_bird","verdict"])
    df=df.sort_values(["verdict","TV"])
    df.to_csv(a.out,sep="\t",index=False)
    print(f"=== confirmation table v2 (filter: >={a.min_reads} reads AND >={a.min_pct}% of bird) ===")
    print(df.to_string(index=False))
    print(f"\n=== verdict summary ===")
    print(df["verdict"].value_counts().to_string())
    print(f"\nwrote {a.out}")

if __name__=="__main__": main()
