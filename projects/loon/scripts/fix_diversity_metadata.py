#!/usr/bin/env python3
"""Create current-scheme 16S diversity metadata: full sample-IDs (match rarefied table)
+ canonical Group (Marine->Trauma, Diseased->Disease) + current EcoSeason.
Overwrites Group from metadata_16S_ageclass.tsv (the canonical source). Writes NEW file.
Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# canonical grouping (bare TV -> current Group/EcoSeason)
canon={}
cf='metadata/metadata_16S_ageclass.tsv'
ch=open(cf).readline().rstrip('\n').split('\t'); cci={k:i for i,k in enumerate(ch)}
for l in open(cf).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[cci['TV']])
    if tv: canon[tv]=(c[cci['Disease_vs_Trauma']], c[cci['EcoSeason']])

# source file with correct full sample-IDs
SRC='metadata/qiime/metadata_16S_dvt_withBycatch.tsv'
OUT='metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv'
lines=open(SRC).read().splitlines()
hdr=lines[0].split('\t')
gi=hdr.index('Group') if 'Group' in hdr else hdr.index('Disease_vs_Trauma')
si=hdr.index('EcoSeason')
out=[lines[0]]
changes=0
for l in lines[1:]:
    c=l.split('\t'); tv=norm(c[0])
    # preserve q2:types row if present
    if c[0].startswith('#'): out.append(l); continue
    if tv and tv in canon:
        newg,news=canon[tv]
        while len(c)<=max(gi,si): c.append('')
        if c[gi]!=newg or c[si]!=news: changes+=1
        c[gi]=newg; c[si]=news
    out.append('\t'.join(c))
open(OUT,'w').write('\n'.join(out)+'\n')

from collections import Counter
rows=[l.split('\t') for l in out[1:] if norm(l.split('\t')[0])]
print('wrote',OUT)
print('rows changed:',changes)
print('NEW Group:',dict(Counter(r[gi] for r in rows)))
print('NEW EcoSeason:',dict(Counter(r[si] for r in rows)))
# verify bycatch now Trauma
bycatch={'TV220031','TV230063','TV240057','TV250063','TV250064'}
print('bycatch now:',[(norm(r[0]),r[gi]) for r in rows if norm(r[0]) in bycatch])
