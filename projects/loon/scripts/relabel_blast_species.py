import pandas as pd, sys
inf="analysis_DvT_2026-07-08/blast/parasite_hits.tsv"
out="analysis_DvT_2026-07-08/blast/parasite_hits_labeled.tsv"
df=pd.read_csv(inf,sep="\t",dtype=str)
df["pident"]=pd.to_numeric(df["pident"],errors="coerce")
def lab(r):
    p=r["pident"]; sp=str(r["blast_species"]).strip(); g=sp.split()[0] if sp else sp
    return sp if p>=97 else (g+" sp." if p>=90 else "consistent with "+g)
df["reported_label"]=df.apply(lab,axis=1)
c=list(df.columns); c.insert(c.index("blast_species")+1,c.pop(c.index("reported_label"))); df=df[c]
df.to_csv(out,sep="\t",index=False)
ch=df[df["blast_species"].str.strip()!=df["reported_label"].str.strip()]
seen=set()
for _,r in ch.iterrows():
    k=(r["blast_species"],round(r["pident"]),r["reported_label"])
    if k in seen: continue
    seen.add(k); print(r["blast_species"],"(%d%%)"%r["pident"],"->",r["reported_label"])
print("species-tier kept:",(df["pident"]>=97).sum(),"| total rows:",len(df))
