#!/usr/bin/env python3
"""v2: adults-only taxonomy metadata, restricted to EXACTLY the rarefied-diversity-cohort
birds first (so it matches Fig 2's 26/adults), THEN adults. Fixes the 34-vs-26 mismatch.
Run in project root."""
import re, subprocess
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# exact rarefied sample-ids (the 26)
subprocess.run(['qiime','tools','export','--input-path','qiime2/diversity/core_metrics_16S/rarefied_table.qza','--output-path','/tmp/rt'],capture_output=True)
subprocess.run(['biom','convert','-i','/tmp/rt/feature-table.biom','-o','/tmp/rt/ft.tsv','--to-tsv'],capture_output=True)
rare_ids=set(x for x in open('/tmp/rt/ft.tsv').read().splitlines()[1].split('\t')[1:] if x.strip())

SRC='metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv'
lines=open(SRC).read().splitlines()
hdr=lines[0].split('\t'); hi={k:i for i,k in enumerate(hdr)}
ai=hi['AgeClass']
out=[lines[0]]; kept=[]
for l in lines[1:]:
    c=l.split('\t')
    if c[0].startswith('#'): out.append(l); continue
    if c[0] not in rare_ids: continue          # ONLY the 26 rarefied birds
    if (c[ai] if ai<len(c) else '').strip().lower()=='adult':
        out.append(l); kept.append((norm(c[0]), c[hi['EcoSeason']]))
OUT='metadata/qiime/metadata_16S_ADULTS_taxonomy_2026-07-14.tsv'
open(OUT,'w').write('\n'.join(out)+'\n')
from collections import Counter
print('wrote',OUT)
print('adults in rarefied-26 cohort:', len(kept), '(should be 18)')
print('by EcoSeason:', dict(Counter(e for _,e in kept)), '(should be Breeding 10 / Saltwater 6 / FW-nb 2)')
print('birds:', sorted(k[0] for k in kept))
