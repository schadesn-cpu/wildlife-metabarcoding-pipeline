#!/usr/bin/env python3
"""Build adults-only metadata (all seasons) restricted to rarefied-table birds,
for the adults-only COD_final and DvT tests. Run in project root."""
import re, subprocess
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# exact rarefied sample-ids
subprocess.run(['qiime','tools','export','--input-path','qiime2/diversity/core_metrics_16S/rarefied_table.qza','--output-path','/tmp/rt'],capture_output=True)
subprocess.run(['biom','convert','-i','/tmp/rt/feature-table.biom','-o','/tmp/rt/ft.tsv','--to-tsv'],capture_output=True)
rare_ids=set(x for x in open('/tmp/rt/ft.tsv').read().splitlines()[1].split('\t')[1:] if x.strip())

F='metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv'
lines=open(F).read().splitlines()
hdr=lines[0].split('\t'); ci={k:i for i,k in enumerate(hdr)}
ai=ci['AgeClass']
out=[lines[0]]; kept=[]
for l in lines[1:]:
    c=l.split('\t')
    if c[0].startswith('#'): out.append(l); continue
    if c[0] not in rare_ids: continue
    if (c[ai] if ai<len(c) else '').strip().lower()=='adult':
        out.append(l); kept.append((norm(c[0]), c[ci['COD_final']], c[ci['Group']], c[ci['EcoSeason']]))
open('metadata/qiime/metadata_16S_ADULTS_all_2026-07-13.tsv','w').write('\n'.join(out)+'\n')
from collections import Counter
print('adults (all seasons) in rarefied 26:', len(kept))
print('  COD_final:', dict(Counter(k[1] for k in kept)))
print('  Group/DvT:', dict(Counter(k[2] for k in kept)))
print('  EcoSeason:', dict(Counter(k[3] for k in kept)))
