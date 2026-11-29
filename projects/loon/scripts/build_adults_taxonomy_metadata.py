#!/usr/bin/env python3
"""Build adults-only metadata for the Fig 3 taxonomy barplot (all 3 seasons).
Uses canonical AgeClass. Unrarefied relabund cohort = all adult sequenced birds
(not restricted to the rarefied 26 — taxonomy uses all classified reads).
Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# canonical AgeClass + EcoSeason (bare TV)
canon={}
cf='metadata/metadata_16S_ageclass_CODfinal.tsv'
ch=open(cf).readline().rstrip('\n').split('\t'); cci={k:i for i,k in enumerate(ch)}
for l in open(cf).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[cci['TV']])
    if tv: canon[tv]=(c[cci['AgeClass']], c[cci['EcoSeason']])

# start from the diversity metadata (has full sample-IDs), keep adults only
SRC='metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv'
lines=open(SRC).read().splitlines()
hdr=lines[0].split('\t'); hi={k:i for i,k in enumerate(hdr)}
out=[lines[0]]; kept=[]
for l in lines[1:]:
    c=l.split('\t')
    if c[0].startswith('#'): out.append(l); continue
    tv=norm(c[0])
    if tv and tv in canon and canon[tv][0].strip().lower()=='adult':
        out.append(l); kept.append((tv, canon[tv][1]))
OUT='metadata/qiime/metadata_16S_ADULTS_taxonomy_2026-07-14.tsv'
open(OUT,'w').write('\n'.join(out)+'\n')
from collections import Counter
print('wrote',OUT)
print('adults total:', len(kept))
print('by EcoSeason:', dict(Counter(e for _,e in kept)))
print()
print('NOTE: this is adults among the diversity-metadata birds. Taxonomy uses unrarefied')
print('relabund, so ALL adult sequenced birds present in the relabund table will plot.')
