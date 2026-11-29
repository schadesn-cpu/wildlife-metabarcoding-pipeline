#!/usr/bin/env python3
"""Baseline gut community on the ADULTS cohort (matching Fig 3 / the 16S analysis cohort).
Mean relative abundance of top genera + phyla across the 18 adults. Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# get the 18 adults from the taxonomy display metadata (rarefied-cohort adults)
adult_ids=set()
for cand in ['metadata/qiime/metadata_16S_ADULTS_taxonomy_DISPLAY.tsv',
             'metadata/qiime/metadata_16S_ADULTS_taxonomy_2026-07-14.tsv']:
    import os
    if os.path.exists(cand):
        for l in open(cand).read().splitlines()[1:]:
            tv=norm(l.split('\t')[0])
            if tv: adult_ids.add(tv)
        break
print(f"adults cohort: {len(adult_ids)} birds\n")

def top_means(path, level_name, keep, n=10):
    lines=open(path).read().splitlines(); hdr=lines[0].split('\t')
    bcol=[i for i,h in enumerate(hdr) if norm(h) and norm(h) in keep]
    nb=len(bcol)
    rows=[]
    for l in lines[1:]:
        c=l.split('\t'); vals=[]
        for i in bcol:
            try: vals.append(float(c[i]))
            except: vals.append(0.0)
        rows.append((c[0],vals))
    tot=[0.0]*nb
    for _,vals in rows:
        for j,v in enumerate(vals): tot[j]+=v
    means={}
    for name,vals in rows:
        m=sum(v/tot[j] for j,v in enumerate(vals) if tot[j]>0)
        means[name]=100*m/nb
    print(f"=== {level_name}: mean rel. abundance across {nb} adults ===")
    for name,m in sorted(means.items(),key=lambda x:-x[1])[:n]:
        short=name.split(';')[-1] if ';' in name else name
        print(f"  {m:5.1f}%  {short[:55]}")
    print()

import os
for lvl,fnames in [('Genus (L6)',['taxonomy_relabund_L6_16S.tsv','taxonomy_counts_L6_16S.tsv']),
                   ('Phylum (L2)',['taxonomy_relabund_L2_16S.tsv','taxonomy_counts_L2_16S.tsv',
                                   'taxonomy_relabund_L3_16S.tsv','taxonomy_counts_L3_16S.tsv'])]:
    got=False
    for fn in fnames:
        p=f'results/16S/all/taxonomy/{fn}'
        if os.path.exists(p):
            top_means(p, lvl+(' [from '+fn.split('_')[1]+']' if 'counts' in fn else ''), adult_ids)
            got=True; break
    if not got: print(f"(no table found for {lvl}: tried {fnames})\n")
