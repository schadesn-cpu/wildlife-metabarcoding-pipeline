#!/usr/bin/env python3
"""DETERMINISTIC COD counts — the ONE source for COD subcategory numbers in the paper.
Reads COD_category from canonical metadata, reports counts for BOTH cohorts explicitly.
Run on ron in project root. Any COD number in the manuscript must come from here.
"""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

f='metadata/metadata_16S_ageclass.tsv'
h=open(f).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(h)}

# gut-sequenced birds = the 35 (defined by having 16S data). Hardcode from ground truth:
SEQUENCED={'TV220031','TV230007','TV230018','TV230045','TV230048','TV230050','TV230054',
'TV230062','TV230063','TV230067','TV230084','TV230115','TV230123','TV230124','TV240006',
'TV240036','TV240037','TV240038','TV240041','TV240042','TV240046','TV240048','TV240049',
'TV240050','TV240056','TV240057','TV240059','TV240062','TV240069','TV240083','TV240100',
'TV240106','TV250048','TV250063','TV250064'}

rows=[]
for l in open(f).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if not tv: continue
    dvt=c[ci['Disease_vs_Trauma']] if ci['Disease_vs_Trauma']<len(c) else ''
    cat=c[ci['COD_category']] if 'COD_category' in ci and ci['COD_category']<len(c) else ''
    sub=c[ci['COD_subcategory']] if 'COD_subcategory' in ci and ci['COD_subcategory']<len(c) else ''
    rows.append((tv,dvt,cat,sub))

from collections import Counter
def report(label, keep):
    disease=[(tv,cat,sub) for tv,dvt,cat,sub in rows if 'disease' in dvt.lower() and keep(tv)]
    print(f"\n=== {label}: {len(disease)} disease birds ===")
    cats=Counter(cat for _,cat,_ in disease)
    for cat,n in sorted(cats.items(), key=lambda x:-x[1]):
        tvs=[tv for tv,c,_ in disease if c==cat]
        print(f"  {cat}: n={n}  {sorted(tvs)}")
    # lead confirmed vs suspected
    lead=[tv for tv,c,_ in disease if c=='Lead']
    print(f"  [Lead detail: {sorted(lead)}]")
    print(f"  [NOTE: TV240048 = suspected/unconfirmed lead (shotgun pellets, no absorption confirm)]")

report("FULL NECROPSY disease cohort", lambda tv: True)
report("GUT-SEQUENCED disease cohort (n should be 14)", lambda tv: tv in SEQUENCED)
print("\n(Use the cohort that matches the sentence. 'amplicon/GI cohort' -> use GUT-SEQUENCED.)")
