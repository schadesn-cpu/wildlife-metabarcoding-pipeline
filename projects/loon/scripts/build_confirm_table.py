import pandas as pd, re
def norm(s):
    m=re.search(r"TV\d{5,6}",str(s).upper()); return m.group(0) if m else None

lab=pd.read_csv("analysis_DvT_2026-07-08/blast/parasite_hits_labeled.tsv",sep="\t",dtype=str)
lab["pident"]=pd.to_numeric(lab["pident"],errors="coerce")

# map genus keywords in necropsy PI text -> whether a matching BLAST genus exists per bird
# build per-bird set of (reported_label, genus, tier, maxpid)
bird_hits={}
for _,r in lab.iterrows():
    for tok in str(r["birds"]).split(";"):
        tv=norm(tok)
        if not tv: continue
        g=str(r["reported_label"]).replace("consistent with ","").split()[0]
        bird_hits.setdefault(tv,[]).append((r["reported_label"],g.lower(),r["pident"]))

# blind-spot categories: 18S not expected to detect
BLIND=['nematoda','acanthocephala','aspergillus','avipox','sarcocystis']  # tissue/fungal/viral
LUMINAL=['coccidia','malaria','cestoda','trematoda','schistosoma','giardia','isospora']

raw=open("metadata/COD_evidence_streams.tsv").read().splitlines()
start=next(i for i,l in enumerate(raw) if l.split("\t")[0]=="TV")
cod=pd.read_csv("metadata/COD_evidence_streams.tsv",sep="\t",dtype=str,skiprows=start).fillna("")

DIAG_GENUS={'coccidia':['eimeria','isospora','choleoeimeria','atoxoplasma','cystoisospora'],
            'malaria':['plasmodium','haemoproteus','leucocytozoon'],
            'cestoda':['schistocephalus','diphyllobothrium','ligula'],
            'trematoda':['digenea','schistosoma'],
            'schistosoma':['schistosoma','digenea']}

rows=[]
for _,rr in cod.iterrows():
    tv=norm(rr["TV"]); pi=rr.get("PI_Listed","").strip()
    if not pi: continue
    hits=bird_hits.get(tv,[])
    for diag in [d.strip() for d in re.split(r"[;,]",pi) if d.strip()]:
        dl=diag.lower().split("(")[0].strip()
        # find a matching BLAST hit
        gset=DIAG_GENUS.get(dl,[dl])
        match=[h for h in hits if any(gg in h[1] for gg in gset)]
        if match:
            best=max(match,key=lambda x:x[2])
            tier="species" if best[2]>=97 else ("genus" if best[2]>=90 else "consistent")
            verdict=f"confirmed-{tier}"
            label=best[0]; pid=f"{best[2]:.1f}"
        else:
            label="—"; pid="—"
            if any(b in dl for b in BLIND):
                verdict="no-support-expected(18S-blind)"
            elif any(l in dl for l in LUMINAL):
                verdict="no-support-unexpected"
            else:
                verdict="no-support(generic/na)"
        rows.append({"TV":tv,"necropsy_diagnosis":diag,"BLAST_label":label,
                     "pident":pid,"verdict":verdict})

# subclinical: BLAST parasites in birds with NO necropsy PI diagnosis
pi_birds=set(norm(t) for t in cod[cod["PI_Listed"].str.strip()!=""]["TV"])
for tv,hits in bird_hits.items():
    if tv in pi_birds: continue
    best=max(hits,key=lambda x:x[2])
    tier="species" if best[2]>=97 else ("genus" if best[2]>=90 else "consistent")
    rows.append({"TV":tv,"necropsy_diagnosis":"(none listed)","BLAST_label":best[0],
                 "pident":f"{best[2]:.1f}","verdict":f"subclinical-detection-{tier}"})

out=pd.DataFrame(rows).sort_values(["verdict","TV"])
out.to_csv("analysis_DvT_2026-07-08/blast/diagnosis_confirmation_table.tsv",sep="\t",index=False)
print(out.to_string(index=False))
print("\nwrote diagnosis_confirmation_table.tsv")
