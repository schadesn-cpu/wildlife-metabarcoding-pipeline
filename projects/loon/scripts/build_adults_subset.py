#!/usr/bin/env python3
"""Build adults-only Breeding+Saltwater metadata, restricted to EXACTLY the birds
in the rarefied table. Fixes the 34-vs-26 mismatch. Run in project root."""
import re, subprocess
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# 1. get exact sample-ids in the rarefied table
subprocess.run(['qiime','tools','export','--input-path','qiime2/diversity/core_metrics_16S/rarefied_table.qza','--output-path','/tmp/rt'],capture_output=True)
subprocess.run(['biom','convert','-i','/tmp/rt/feature-table.biom','-o','/tmp/rt/ft.tsv','--to-tsv'],capture_output=True)
rare_ids=set(x for x in open('/tmp/rt/ft.tsv').read().splitlines()[1].split('\t')[1:] if x.strip())

# 2. read the diversity metadata, keep ONLY rows whose sample-id is in the rarefied table
f='metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv'
lines=open(f).read().splitlines()
hdr=lines[0].split('\t'); ci={k:i for i,k in enumerate(hdr)}
ai=ci['AgeClass']; si=ci['EcoSeason']

# full subset (all 26 rarefied birds) — for reference
full=[lines[0]]
adults_brsw=[lines[0]]
kept_full=[]; kept_a=[]
for l in lines[1:]:
    c=l.split('\t')
    if c[0].startswith('#'): full.append(l); adults_brsw.append(l); continue
    sid=c[0]
    if sid not in rare_ids: continue   # ONLY rarefied-table birds
    full.append(l); kept_full.append(norm(sid))
    ac=c[ai] if ai<len(c) else ''; eco=c[si] if si<len(c) else ''
    if ac.strip().lower()=='adult' and eco in ('Breeding','Saltwater'):
        adults_brsw.append(l); kept_a.append((norm(sid),eco))

open('metadata/qiime/metadata_16S_rare26_2026-07-13.tsv','w').write('\n'.join(full)+'\n')
open('metadata/qiime/metadata_16S_ADULTS_BrvSw_2026-07-13.tsv','w').write('\n'.join(adults_brsw)+'\n')
from collections import Counter
print('rarefied-table birds in metadata:', len(kept_full), '(should be 26)')
print('adults Breeding+Saltwater (should be 16: 10 Br / 6 Sw):', len(kept_a), dict(Counter(e for _,e in kept_a)))
print('  birds:', sorted(kept_a))
