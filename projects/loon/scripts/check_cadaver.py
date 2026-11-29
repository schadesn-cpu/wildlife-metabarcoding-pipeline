#!/usr/bin/env python3
"""Show Cadaver Condition values for the rarefied 26, and cross-tab against EcoSeason
(to check if decomposition correlates with season = potential confound). Run in project root."""
import re, subprocess
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None
subprocess.run(['qiime','tools','export','--input-path','qiime2/diversity/core_metrics_16S/rarefied_table.qza','--output-path','/tmp/rt'],capture_output=True)
subprocess.run(['biom','convert','-i','/tmp/rt/feature-table.biom','-o','/tmp/rt/ft.tsv','--to-tsv'],capture_output=True)
rare={norm(x) for x in open('/tmp/rt/ft.tsv').read().splitlines()[1].split('\t') if norm(x)}

f='metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv'
h=open(f).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(h)}
cad_col=None
for cand in ['Cadaver Condition','Cadaver_Condition','Cadaver','Condition']:
    if cand in ci: cad_col=cand; break
print("cadaver column:", cad_col)
if not cad_col:
    print("columns:", h); raise SystemExit

from collections import Counter, defaultdict
vals=[]; xtab=defaultdict(lambda: Counter())
for l in open(f).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[0])
    if tv not in rare: continue
    cad=c[ci[cad_col]] if ci[cad_col]<len(c) else ''
    eco=c[ci['EcoSeason']] if ci['EcoSeason']<len(c) else ''
    vals.append(cad); xtab[cad][eco]+=1
print("\nCadaver Condition (rarefied 26):", dict(Counter(vals)))
print("\ncross-tab Cadaver x EcoSeason (confound check):")
for cad,seasons in xtab.items():
    print(f"  {cad!r}: {dict(seasons)}")
