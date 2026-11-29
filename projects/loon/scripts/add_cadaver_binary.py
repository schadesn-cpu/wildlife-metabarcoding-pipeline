#!/usr/bin/env python3
"""Add CadaverBin (Good vs Compromised[Moderate+Poor]) to diversity metadata.
'missing' -> blank (will be excluded by QIIME). Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None
F='metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv'
lines=open(F).read().splitlines()
hdr=lines[0].split('\t'); ci={k:i for i,k in enumerate(hdr)}
cad_i=ci['Cadaver Condition']
if 'CadaverBin' in hdr:
    bi=hdr.index('CadaverBin'); new_hdr=hdr
else:
    bi=len(hdr); new_hdr=hdr+['CadaverBin']
out=['\t'.join(new_hdr)]
for l in lines[1:]:
    c=l.split('\t')
    if c[0].startswith('#'):
        while len(c)<len(new_hdr): c.append('categorical')
        out.append('\t'.join(c)); continue
    cad=(c[cad_i] if cad_i<len(c) else '').strip()
    if cad=='Good': b='Good'
    elif cad in ('Moderate','Poor'): b='Compromised'
    else: b=''   # missing -> blank, QIIME drops it
    while len(c)<len(new_hdr): c.append('')
    c[bi]=b
    out.append('\t'.join(c))
open(F,'w').write('\n'.join(out)+'\n')
import subprocess
subprocess.run(['qiime','tools','export','--input-path','qiime2/diversity/core_metrics_16S/rarefied_table.qza','--output-path','/tmp/rt'],capture_output=True)
subprocess.run(['biom','convert','-i','/tmp/rt/feature-table.biom','-o','/tmp/rt/ft.tsv','--to-tsv'],capture_output=True)
rare={norm(x) for x in open('/tmp/rt/ft.tsv').read().splitlines()[1].split('\t') if norm(x)}
from collections import Counter
h2=out[0].split('\t'); hh={k:i for i,k in enumerate(h2)}
d=[c.split('\t')[hh['CadaverBin']] for c in out[1:] if norm(c.split('\t')[0]) in rare]
print('CadaverBin (rarefied 26):', dict(Counter(d)))
