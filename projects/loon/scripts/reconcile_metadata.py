#!/usr/bin/env python3
"""Reconcile MiFish/cytB metadata to the canonical grouping.
Reads the existing ecoseason metadata (preserves sample-ids + all columns),
overwrites Group <- Disease_vs_Trauma and Season <- EcoSeason from the
canonical source (metadata_16S_ageclass.tsv). Writes a NEW file and reports every change.
"""
import re, sys
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

CANON='metadata/metadata_16S_ageclass.tsv'
SRC='metadata/qiime/metadata_MiFish_ecoseason.tsv'
OUT='metadata/qiime/metadata_MiFish_current_2026-07-10.tsv'

# load canonical grouping
canon={}
h=open(CANON).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(h)}
for l in open(CANON).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if tv: canon[tv]=(c[ci['Disease_vs_Trauma']], c[ci['EcoSeason']])

# rewrite source file
lines=open(SRC).read().splitlines()
hdr=lines[0].split('\t')
gi=hdr.index('Group'); si=hdr.index('Season')
out=[lines[0]]
changes=[]
for l in lines[1:]:
    c=l.split('\t')
    tv=norm(c[0])
    if tv and tv in canon:
        newg, news = canon[tv]
        oldg = c[gi] if len(c)>gi else ''
        olds = c[si] if len(c)>si else ''
        # pad row if short
        while len(c)<=max(gi,si): c.append('')
        if c[gi]!=newg or c[si]!=news:
            changes.append((tv, oldg, newg, olds, news))
        c[gi]=newg; c[si]=news
    out.append('\t'.join(c))

open(OUT,'w').write('\n'.join(out)+'\n')
print('wrote', OUT)
print('changes made:')
for tv,og,ng,os_,ns in sorted(changes):
    g = f'Group {og}->{ng}' if og!=ng else ''
    s = f'Season [{os_}]->[{ns}]' if os_!=ns else ''
    print(f'  {tv}: {g}  {s}')
print()
# final tally
from collections import Counter
g=[]; s=[]
for l in out[1:]:
    c=l.split('\t'); tv=norm(c[0])
    if tv: g.append(c[gi]); s.append(c[si])
print('FINAL Group:', dict(Counter(g)))
print('FINAL Season:', dict(Counter(s)))
print('bird rows:', len(g))
