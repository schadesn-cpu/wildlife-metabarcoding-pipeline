#!/usr/bin/env python3
"""Baseline gut community: mean relative abundance of top phyla (L2) and genera (L6)
across the rarefied 16S cohort. For the Results baseline paragraph. Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

def top_means(path, level_name, n=8):
    lines=open(path).read().splitlines()
    hdr=lines[0].split('\t')
    bcol=[i for i,h in enumerate(hdr) if norm(h)]
    nb=len(bcol)
    rows=[]
    for l in lines[1:]:
        c=l.split('\t')
        vals=[]
        for i in bcol:
            try: vals.append(float(c[i]))
            except: vals.append(0.0)
        # if counts (not relabund), we normalize per bird below; detect by max>1
        rows.append((c[0], vals))
    # normalize each bird to proportions, then mean across birds
    # first get per-bird totals
    tot=[0.0]*nb
    for _,vals in rows:
        for j,v in enumerate(vals): tot[j]+=v
    means={}
    for name,vals in rows:
        m=0.0
        for j,v in enumerate(vals):
            if tot[j]>0: m+=v/tot[j]
        means[name]=100*m/nb
    print(f"=== {level_name}: mean relative abundance across {nb} birds ===")
    for name,m in sorted(means.items(), key=lambda x:-x[1])[:n]:
        short=name.split(';')[-1] if ';' in name else name
        print(f"  {m:5.1f}%  {short[:55]}")
    print()

# phylum L2 and genus L6 — try relabund first, fall back to counts
import os
for lvl,fname in [('Phylum (L2)','taxonomy_relabund_L2_16S.tsv'),
                  ('Genus (L6)','taxonomy_relabund_L6_16S.tsv')]:
    p=f'results/16S/all/taxonomy/{fname}'
    if os.path.exists(p):
        top_means(p, lvl)
    else:
        # fall back to counts
        pc=p.replace('relabund','counts')
        if os.path.exists(pc):
            print(f"(using counts table for {lvl})")
            top_means(pc, lvl)
        else:
            print(f"NOT FOUND: {p}")
