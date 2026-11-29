#!/usr/bin/env python3
"""Confirm which metadata file to use for the 16S diversity rerun, and that its
sample-ids match the rarefied table + have current EcoSeason/Group/AgeClass/Sex."""
import re, subprocess
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# get the 26 sample-ids in the rarefied table
subprocess.run(['qiime','tools','export','--input-path','qiime2/diversity/core_metrics_16S/rarefied_table.qza','--output-path','/tmp/rt'],capture_output=True)
subprocess.run(['biom','convert','-i','/tmp/rt/feature-table.biom','-o','/tmp/rt/ft.tsv','--to-tsv'],capture_output=True)
L=open('/tmp/rt/ft.tsv').read().splitlines()
rt_ids=[x for x in L[1].split('\t')[1:] if x.strip()]
print(f"rarefied table: {len(rt_ids)} sample-ids")
print(f"  example id: {rt_ids[0]!r}")
print()

# check candidate metadata files: do their sample-ids match, and do they have current cols?
import glob
cands=['metadata/metadata_16S_ageclass.tsv','metadata/qiime/metadata_16S_ecoseason_merged.tsv',
       'metadata/qiime/metadata_16S_dvt_withBycatch.tsv','metadata/qiime/metadata_16S.tsv']
for f in cands:
    try:
        hdr=open(f).readline().rstrip('\n').split('\t')
    except: 
        print(f"  {f}: MISSING"); continue
    ids=set()
    for l in open(f).read().splitlines()[1:]:
        ids.add(l.split('\t')[0])
    # how many rt_ids are found in this metadata (exact id match)?
    match=sum(1 for x in rt_ids if x in ids)
    has_eco='EcoSeason' in hdr or 'ecoseason' in [h.lower() for h in hdr]
    has_grp=any(h in hdr for h in ['Group','Disease_vs_Trauma'])
    has_age='AgeClass' in hdr; has_sex='Sex' in hdr
    seasoncol=[h for h in hdr if 'season' in h.lower()]
    print(f"  {f}")
    print(f"    id-match: {match}/{len(rt_ids)} | EcoSeason:{has_eco} Group/DvT:{has_grp} Age:{has_age} Sex:{has_sex} | seasoncols={seasoncol}")
