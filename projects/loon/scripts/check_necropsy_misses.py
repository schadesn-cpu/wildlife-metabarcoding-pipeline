#!/usr/bin/env python3
"""Verify the necropsy-vs-18S concordance in detail:
 1. Do TV230075/TV230098 (necropsy malaria) have 18S data at all? Plasmodium reads?
 2. TV240069 missed nematode/acanthocephalan: what were the actual reads (0 or sub-10)?
 3. Full read counts for every necropsy-named parasite in every named bird.
Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None
cf='results/18S/all/taxonomy/taxonomy_counts_L6_18S.tsv'
lines=open(cf).read().splitlines(); hdr=lines[0].split('\t')
bcol={i:norm(h) for i,h in enumerate(hdr) if norm(h)}
allb=set(bcol.values())

GROUPS={'Coccidia':['Eimeriida'],'Trematoda':['Trematoda'],'Haemosporida':['Haemosporida'],
        'Cestoda':['Cestoda'],'Acanthocephala':['Acanthocephala'],'Nematoda':['Nematoda']}
# reads per bird per group
det={g:{tv:0 for tv in allb} for g in GROUPS}
for l in lines[1:]:
    c=l.split('\t'); lin=c[0]
    for i,tv in bcol.items():
        try: v=float(c[i])
        except: v=0
        for g,kws in GROUPS.items():
            if any(k in lin for k in kws): det[g][tv]+=v

# 1. malaria birds in 18S?
print("=== (1) necropsy-malaria birds: in 18S cohort? Plasmodium reads? ===")
for tv in ['TV240059','TV230075','TV230098']:
    inn = tv in allb
    hae = det['Haemosporida'].get(tv,0) if inn else 'NA'
    print(f"  {tv}: in18S={inn}  Haemosporida_reads={hae}")

# 2 & 3. every necropsy-named bird x its named parasites: actual reads
print("\n=== (2/3) necropsy-named parasite read counts per bird (floor=10) ===")
named={
 'TV230018':['Coccidia'],
 'TV240042':['Trematoda'],
 'TV240059':['Haemosporida'],
 'TV240069':['Coccidia','Nematoda','Acanthocephala'],
 'TV230075':['Haemosporida'],
 'TV230098':['Haemosporida'],
}
for tv,cats in named.items():
    if tv not in allb:
        print(f"  {tv}: NOT in 18S cohort"); continue
    print(f"  {tv}:")
    for cat in cats:
        r=det[cat].get(tv,0)
        status='DETECTED' if r>=10 else ('sub-10' if r>0 else 'ZERO')
        print(f"      {cat:16} {int(r):>6} reads  [{status}]")
