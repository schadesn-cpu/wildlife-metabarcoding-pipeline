#!/usr/bin/env python3
"""First-pass Enterococcus untangling: per-bird Enterococcus rel. abundance joined to
Collection_source, Cadaver Condition, EcoSeason, Location. Ranks birds by Enterococcus
to see what the high-Enterococcus birds share. Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# 1. Enterococcus rel abundance per bird from L6 relabund
rel='results/16S/all/taxonomy/taxonomy_relabund_L6_16S.tsv'
lines=open(rel).read().splitlines()
hdr=lines[0].split('\t')
# find the Enterococcus row
ent={}
for l in lines[1:]:
    c=l.split('\t')
    if 'Enterococcus' in c[0]:
        for col,val in zip(hdr[1:], c[1:]):
            tv=norm(col)
            if tv:
                ent[tv]=ent.get(tv,0.0)+float(val)  # sum if multiple Enterococcus rows
print("Enterococcus rows found; birds with values:", len(ent))

# 2. metadata join
f='metadata/metadata_16S_ageclass_CODfinal.tsv'
h=open(f).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(h)}
def g(c,col): return c[ci[col]] if col in ci and ci[col]<len(c) else ''
rows=[]
for l in open(f).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if not tv: continue
    e=ent.get(tv, None)
    rows.append((tv, e, g(c,'Collection_source'), g(c,'Cadaver Condition'),
                 g(c,'EcoSeason'), g(c,'State Found'), g(c,'AgeClass'), g(c,'Disease_vs_Trauma')))

# 3. rank by Enterococcus (only birds with 16S data / an Enterococcus value)
have=[r for r in rows if r[1] is not None]
have.sort(key=lambda r: -r[1])
print(f"\n{'TV':10} {'Ent%':>6}  {'Source':7} {'Cadaver':9} {'Season':22} {'Age':12} {'DvT':8} Location")
print("-"*115)
for tv,e,src,cad,eco,loc,age,dvt in have:
    ent_pct = f"{e*100:.1f}" if e is not None else "NA"
    print(f"{tv:10} {ent_pct:>6}  {src:7} {cad:9} {eco:22} {age:12} {dvt:8} {loc}")

# 4. quick summary: high-Enterococcus (>20%) birds — what do they share?
print("\n=== HIGH-Enterococcus birds (>20% rel abund) ===")
high=[r for r in have if r[1] and r[1]>0.20]
from collections import Counter
if high:
    print("n =", len(high))
    print("by Collection_source:", dict(Counter(r[2] for r in high)))
    print("by Cadaver Condition:", dict(Counter(r[3] for r in high)))
    print("by EcoSeason:", dict(Counter(r[4] for r in high)))
    print("by DvT:", dict(Counter(r[7] for r in high)))
    print("locations:", [r[5] for r in high])
