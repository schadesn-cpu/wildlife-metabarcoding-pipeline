#!/usr/bin/env python3
"""Compare EcoSeason assignments: OLD diversity metadata vs CURRENT, for the 26
rarefied birds. Shows which birds changed season -> explains the PERMANOVA shift.
Run in project root."""
import re, subprocess
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# the 26 rarefied birds
subprocess.run(['qiime','tools','export','--input-path','qiime2/diversity/core_metrics_16S/rarefied_table.qza','--output-path','/tmp/rt'],capture_output=True)
subprocess.run(['biom','convert','-i','/tmp/rt/feature-table.biom','-o','/tmp/rt/ft.tsv','--to-tsv'],capture_output=True)
L=open('/tmp/rt/ft.tsv').read().splitlines()
rare_ids=[x for x in L[1].split('\t')[1:] if x.strip()]
rare_tv={norm(x) for x in rare_ids}

def load_season(f, idcol=0):
    hdr=open(f).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(hdr)}
    sc='EcoSeason' if 'EcoSeason' in ci else ('Season' if 'Season' in ci else None)
    gc='Group' if 'Group' in ci else ('Disease_vs_Trauma' if 'Disease_vs_Trauma' in ci else None)
    d={}
    for l in open(f).read().splitlines()[1:]:
        c=l.split('\t'); tv=norm(c[idcol])
        if tv: d[tv]=(c[ci[sc]] if sc and ci[sc]<len(c) else '?', c[ci[gc]] if gc and ci[gc]<len(c) else '?')
    return d

OLD='metadata/qiime/metadata_16S_dvt_withBycatch.tsv'   # old scheme (Marine, pre-reconcile seasons)
CUR='metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv'
old=load_season(OLD); cur=load_season(CUR)

from collections import Counter
print("=== EcoSeason composition of the 26 RAREFIED birds ===")
print("OLD :", dict(Counter(old.get(tv,('?',))[0] for tv in rare_tv)))
print("CUR :", dict(Counter(cur.get(tv,('?',))[0] for tv in rare_tv)))
print()
print("=== birds whose SEASON changed (within the 26) ===")
for tv in sorted(rare_tv):
    os_,og=old.get(tv,('?','?')); cs,cg=cur.get(tv,('?','?'))
    if os_!=cs:
        print(f"  {tv}: season {os_} -> {cs}   (group {og}->{cg})")
print()
print("=== birds whose GROUP changed (within the 26) ===")
for tv in sorted(rare_tv):
    og=old.get(tv,('?','?'))[1]; cg=cur.get(tv,('?','?'))[1]
    if og!=cg:
        print(f"  {tv}: group {og} -> {cg}")
