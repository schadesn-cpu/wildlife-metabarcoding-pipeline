#!/usr/bin/env python3
"""
fill_18s_confirm.py -- turn '18S_PI_Confirmed' PENDING flags into real yes/no by
checking whether each necropsy-reported parasite taxon actually appears in that
bird's 18S reads (PR2 taxonomy). Report-based PI_Listed stays the source of the
CLAIM; 18S provides independent CONFIRMATION. Subclinical (18S-only) detections
are deliberately NOT handled here -- those live in the taxonomy tables.

Runs in qiime2-amplicon-2024.5 (pandas only).

INPUTS
------
  --cod       COD_evidence_streams.tsv        (has TV, PI_Listed, 18S_PI_Confirmed)
  --tax       18S PR2 taxonomy.tsv            (exported: Feature ID -> Taxon)
  --table     18S feature-table.tsv           (exported biom->tsv; features x samples)
  --min-reads 1                               (reads to count a taxon as 'detected')

Export the 18S table+taxonomy on ron first, e.g.:
  qiime tools export --input-path qiime2/18S/all/taxonomy/taxonomy.qza --output-path /tmp/18s_tax
  qiime tools export --input-path qiime2/18S/all/dada2/table_no_controls.qza --output-path /tmp/18s_tbl
  biom convert -i /tmp/18s_tbl/feature-table.biom -o /tmp/18s_tbl/feature-table.tsv --to-tsv
"""
import argparse, re, sys
import pandas as pd

# map our PI_Listed organism labels -> substrings to look for in PR2 taxonomy strings
ORG_TAXON = {
    "malaria":            ["haemoproteus","plasmodium","leucocytozoon","haemosporida"],
    "coccidia":           ["eimeri","coccidia","apicomplexa","isospora"],
    "schistosoma":        ["schistosoma","trematoda","digenea"],
    "trematoda":          ["trematoda","digenea"],
    "cestoda":            ["cestoda","eucestoda"],
    "nematoda":           ["nematoda"],
    "acanthocephala":     ["acanthocephala"],
    "sarcocystis":        ["sarcocystis","sarcocystidae"],
    # fungal / viral organisms 18S rDNA generally will NOT confirm -> mark N/A
    "aspergillus":        None,
    "avipox":             None,
    "parasitism(generic)":None,   # unverifiable by design
}

def norm(s): 
    m=re.search(r"TV\d{5,6}",str(s).upper()); return m.group(0) if m else None

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--cod",required=True); ap.add_argument("--tax",required=True)
    ap.add_argument("--table",required=True); ap.add_argument("--min-reads",type=int,default=1)
    ap.add_argument("--strip",default=r"_S\d+$")
    a=ap.parse_args()

    cod=pd.read_csv(a.cod,sep="\t",dtype=str).fillna("")
    tax=pd.read_csv(a.tax,sep="\t",dtype=str)
    taxcol=[c for c in tax.columns if c.lower() in ("taxon","taxonomy")][0]
    fidcol=tax.columns[0]
    tax["tl"]=tax[taxcol].str.lower()

    with open(a.table) as fh: skip=1 if fh.readline().startswith("# Constructed") else 0
    tab=pd.read_csv(a.table,sep="\t",index_col=0,skiprows=skip)
    tab.columns=[re.sub(a.strip,"",str(c)).upper() for c in tab.columns]
    tab=tab.groupby(level=0,axis=1).sum()

    # for each organism substring set, precompute the feature IDs that match
    def features_for(substrs):
        hit=tax[tax["tl"].apply(lambda s: any(x in s for x in substrs))][fidcol].tolist()
        return [f for f in hit if f in tab.index]

    out=[]
    for _,r in cod.iterrows():
        tv=norm(r["TV"]); cur=r["18S_PI_Confirmed"]
        if cur!="PENDING" or not tv or tv not in tab.columns:
            out.append(cur if cur else ("" if not r["PI_Listed"] else "no_18S_sample")); continue
        orgs=[o.strip() for o in r["PI_Listed"].split(";") if o.strip()]
        calls=[]
        for o in orgs:
            subs=ORG_TAXON.get(o,None)
            if subs is None: calls.append(f"{o}:N/A"); continue
            feats=features_for(subs)
            reads=int(tab.loc[feats,tv].sum()) if feats else 0
            calls.append(f"{o}:{'YES' if reads>=a.min_reads else 'no'}({reads})")
        out.append("; ".join(calls))
    cod["18S_PI_Confirmed"]=out
    cod.to_csv(a.cod,sep="\t",index=False)
    print(f"filled {sum('YES' in x or ':no(' in x for x in out)} birds; wrote {a.cod}")
    print("legend: organism:YES(reads) detected | :no(0) reported-but-absent | :N/A not 18S-verifiable")

if __name__=="__main__": main()
