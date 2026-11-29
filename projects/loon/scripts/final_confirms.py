#!/usr/bin/env python3
"""Last confirmations to lock: 18S diversity n, depth-by-DvT. Run in project root."""
import re, subprocess, os
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

grp={}
mf='metadata/metadata_16S_ageclass.tsv'
hh=open(mf).readline().rstrip().split('\t'); ci={k:i for i,k in enumerate(hh)}
for l in open(mf).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if tv: grp[tv]=(c[ci['Disease_vs_Trauma']],c[ci['EcoSeason']])

# 18S diversity rarefied cohort — find the core-metrics dir
print("=== 18S diversity cohort ===")
cand=['qiime2/diversity/core_metrics_18S/rarefied_table.qza',
      'results/18S/all/diversity/core_metrics/rarefied_table.qza',
      'qiime2/18S/all/diversity/core_metrics/rarefied_table.qza']
found=[p for p in cand if os.path.exists(p)]
if not found:
    import glob
    found=glob.glob('**/core_metrics*18S*/rarefied_table.qza',recursive=True) or glob.glob('**/*18S*/**/rarefied_table.qza',recursive=True)
if found:
    subprocess.run(['qiime','tools','export','--input-path',found[0],'--output-path','/tmp/r18'],capture_output=True)
    subprocess.run(['biom','convert','-i','/tmp/r18/feature-table.biom','-o','/tmp/r18/ft.tsv','--to-tsv'],capture_output=True)
    L=open('/tmp/r18/ft.tsv').read().splitlines()
    birds=[norm(x) for x in L[1].split('\t') if norm(x)]
    h=L[1].split('\t'); cs={}
    for l in L[2:]:
        f=l.split('\t')
        for hx,v in zip(h[1:],f[1:]):
            if norm(hx): cs[hx]=cs.get(hx,0)+float(v)
    from collections import Counter
    print(f'  file: {found[0]}')
    print(f'  surviving birds: {len(birds)} | depth: {sorted(set(int(v) for v in cs.values()))[:3]}')
    print('  DvT:', dict(Counter(grp.get(b,("?","?"))[0] for b in birds)))
else:
    print('  no 18S core-metrics rarefied_table found — search manually')

# depth-by-DvT for 18S (parasite section confound check)
print("\n=== 18S sequencing depth by DvT (parasite confound check) ===")
e='results/18S/all/tables/table_filtered_excl_Aves.qza'
subprocess.run(['qiime','tools','export','--input-path',e,'--output-path','/tmp/e18'],capture_output=True)
subprocess.run(['biom','convert','-i','/tmp/e18/feature-table.biom','-o','/tmp/e18/ft.tsv','--to-tsv'],capture_output=True)
L=open('/tmp/e18/ft.tsv').read().splitlines()
h=L[1].split('\t'); depth={}
for l in L[2:]:
    f=l.split('\t')
    for hx,v in zip(h[1:],f[1:]):
        b=norm(hx)
        if b: depth[b]=depth.get(b,0)+float(v)
import statistics as st
dis=sorted(depth[b] for b in depth if grp.get(b,('?',))[0]=='Disease')
tra=sorted(depth[b] for b in depth if grp.get(b,('?',))[0]=='Trauma')
print(f'  Disease: median {int(st.median(dis)):,} (n={len(dis)})')
print(f'  Trauma:  median {int(st.median(tra)):,} (n={len(tra)})')
