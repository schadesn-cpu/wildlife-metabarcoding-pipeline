#!/usr/bin/env python3
"""Add AgeBinary (Adult vs Non_adult) to the diversity metadata for a powered
age test. Non_adult = Chick+Subadult+HatchYearJuv+Ambiguous. Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

F='metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv'
lines=open(F).read().splitlines()
hdr=lines[0].split('\t')
ai=hdr.index('AgeClass')
if 'AgeBinary' in hdr:
    bi=hdr.index('AgeBinary'); new_hdr=hdr
else:
    bi=len(hdr); new_hdr=hdr+['AgeBinary']
out=['\t'.join(new_hdr)]
for l in lines[1:]:
    c=l.split('\t')
    if c[0].startswith('#'):
        while len(c)<len(new_hdr): c.append('categorical')
        out.append('\t'.join(c)); continue
    ac=(c[ai] if ai<len(c) else '').strip()
    ab='Adult' if ac.lower()=='adult' else ('Non_adult' if ac else '')
    while len(c)<len(new_hdr): c.append('')
    c[bi]=ab
    out.append('\t'.join(c))
open(F,'w').write('\n'.join(out)+'\n')

import subprocess
subprocess.run(['qiime','tools','export','--input-path','qiime2/diversity/core_metrics_16S/rarefied_table.qza','--output-path','/tmp/rt'],capture_output=True)
subprocess.run(['biom','convert','-i','/tmp/rt/feature-table.biom','-o','/tmp/rt/ft.tsv','--to-tsv'],capture_output=True)
rare={norm(x) for x in open('/tmp/rt/ft.tsv').read().splitlines()[1].split('\t') if norm(x)}
from collections import Counter
h2=out[0].split('\t'); hi={k:i for i,k in enumerate(h2)}
dist=[c.split('\t')[hi['AgeBinary']] for c in out[1:] if norm(c.split('\t')[0]) in rare]
print('AgeBinary added. Distribution for 26 rarefied birds:', dict(Counter(dist)))
