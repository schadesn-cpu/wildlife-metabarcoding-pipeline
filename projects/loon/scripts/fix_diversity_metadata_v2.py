#!/usr/bin/env python3
"""v2: reconcile 16S diversity metadata FULLY from canonical — Group, EcoSeason,
AND AgeClass, Sex — so every grouping column matches metadata_16S_ageclass.tsv.
Fixes the stale-AgeClass drift. Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# canonical source (bare TV) — the verified grouping
canon={}
cf='metadata/metadata_16S_ageclass.tsv'
ch=open(cf).readline().rstrip('\n').split('\t'); cci={k:i for i,k in enumerate(ch)}
for l in open(cf).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[cci['TV']])
    if tv:
        canon[tv]={
          'Group': c[cci['Disease_vs_Trauma']],
          'EcoSeason': c[cci['EcoSeason']],
          'AgeClass': c[cci['AgeClass']] if 'AgeClass' in cci else '',
          'Sex': c[cci['Sex']] if 'Sex' in cci else '',
        }

SRC='metadata/qiime/metadata_16S_dvt_withBycatch.tsv'  # correct full sample-IDs
OUT='metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv'
lines=open(SRC).read().splitlines()
hdr=lines[0].split('\t'); hi={k:i for i,k in enumerate(hdr)}
out=[lines[0]]
changed={'Group':0,'EcoSeason':0,'AgeClass':0,'Sex':0}
for l in lines[1:]:
    c=l.split('\t')
    if c[0].startswith('#'): out.append(l); continue
    tv=norm(c[0])
    if tv and tv in canon:
        for col in ['Group','EcoSeason','AgeClass','Sex']:
            if col in hi:
                while len(c)<=hi[col]: c.append('')
                if c[hi[col]]!=canon[tv][col]: changed[col]+=1
                c[hi[col]]=canon[tv][col]
    out.append('\t'.join(c))
open(OUT,'w').write('\n'.join(out)+'\n')
print('wrote',OUT)
print('cells changed:',changed)

# verify AgeClass now matches canonical for the rarefied 26
import subprocess
subprocess.run(['qiime','tools','export','--input-path','qiime2/diversity/core_metrics_16S/rarefied_table.qza','--output-path','/tmp/rt'],capture_output=True)
subprocess.run(['biom','convert','-i','/tmp/rt/feature-table.biom','-o','/tmp/rt/ft.tsv','--to-tsv'],capture_output=True)
rare={norm(x) for x in open('/tmp/rt/ft.tsv').read().splitlines()[1].split('\t') if norm(x)}
from collections import Counter
hdr2=out[0].split('\t'); h2={k:i for i,k in enumerate(hdr2)}
ac=[]
for l in out[1:]:
    c=l.split('\t'); tv=norm(c[0])
    if tv in rare: ac.append(c[h2['AgeClass']])
print('AgeClass of the 26 rarefied birds (should be 18 Adult / 8 non-adult):')
print(' ', dict(Counter(ac)))
