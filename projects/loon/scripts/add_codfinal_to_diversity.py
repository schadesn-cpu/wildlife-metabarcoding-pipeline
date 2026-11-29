#!/usr/bin/env python3
"""Add COD_final column to the diversity metadata, pulled from the canonical
CODfinal file, matched by TVID onto the full sample-IDs. No missingness.
Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# canonical COD_final (bare TV -> COD_final)
cf='metadata/metadata_16S_ageclass_CODfinal.tsv'
ch=open(cf).readline().rstrip('\n').split('\t'); cci={k:i for i,k in enumerate(ch)}
codmap={}
for l in open(cf).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[cci['TV']])
    if tv: codmap[tv]=c[cci['COD_final']]

# diversity metadata (full sample-IDs) — add COD_final column
F='metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv'
lines=open(F).read().splitlines()
hdr=lines[0].split('\t')
if 'COD_final' in hdr:
    print('COD_final already present; overwriting values')
    ci=hdr.index('COD_final'); new_hdr=hdr
else:
    ci=len(hdr); new_hdr=hdr+['COD_final']
out=['\t'.join(new_hdr)]
missing=[]
for l in lines[1:]:
    c=l.split('\t')
    if c[0].startswith('#'):
        # q2:types row
        while len(c)<len(new_hdr): c.append('categorical')
        out.append('\t'.join(c)); continue
    tv=norm(c[0])
    val=codmap.get(tv,'')
    if tv and not val: missing.append(tv)
    while len(c)<len(new_hdr): c.append('')
    c[ci]=val
    out.append('\t'.join(c))
open(F,'w').write('\n'.join(out)+'\n')
print('added COD_final to',F)
print('missing COD_final (should be none for TV birds):', missing if missing else 'none')

# verify: COD_final distribution for the 26 rarefied birds
import subprocess
subprocess.run(['qiime','tools','export','--input-path','qiime2/diversity/core_metrics_16S/rarefied_table.qza','--output-path','/tmp/rt'],capture_output=True)
subprocess.run(['biom','convert','-i','/tmp/rt/feature-table.biom','-o','/tmp/rt/ft.tsv','--to-tsv'],capture_output=True)
rare={norm(x) for x in open('/tmp/rt/ft.tsv').read().splitlines()[1].split('\t') if norm(x)}
from collections import Counter
h2=out[0].split('\t'); hi={k:i for i,k in enumerate(h2)}
dist=[]
for l in out[1:]:
    c=l.split('\t'); tv=norm(c[0])
    if tv in rare: dist.append(c[hi['COD_final']])
print('COD_final for the 26 rarefied birds:', dict(Counter(dist)))
