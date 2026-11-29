#!/usr/bin/env python3
"""Compute per-marker analytical cohorts from the CANONICAL tables + grouping.
Run on ron in the project root. Grounds every cohort number in the actual data."""
import re, subprocess, os
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# --- canonical grouping (metadata_16S_ageclass.tsv) ---
grp={}
f='metadata/metadata_16S_ageclass.tsv'
hdr=open(f).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(hdr)}
for l in open(f).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if tv: grp[tv]=(c[ci['Disease_vs_Trauma']], c[ci['EcoSeason']], c[ci.get('AgeClass',0)])

def birds_in_qza(qza, floor=0):
    """return set of TV birds with > floor total reads in a qza table"""
    subprocess.run(['qiime','tools','export','--input-path',qza,'--output-path','/tmp/cc'],capture_output=True)
    subprocess.run(['biom','convert','-i','/tmp/cc/feature-table.biom','-o','/tmp/cc/ft.tsv','--to-tsv'],capture_output=True)
    lines=open('/tmp/cc/ft.tsv').read().splitlines()
    hdr=lines[1].split('\t')
    tot={}
    for l in lines[2:]:
        fld=l.split('\t')
        for h,v in zip(hdr[1:],fld[1:]):
            b=norm(h)
            if b: tot[b]=tot.get(b,0)+float(v)
    subprocess.run(['rm','-rf','/tmp/cc'])
    return {b for b,r in tot.items() if r>floor}

from collections import Counter
def report(name, birds):
    print(f'=== {name}: {len(birds)} birds ===')
    print('  DvT:', dict(Counter(grp.get(b,("?","?","?"))[0] for b in birds)))
    print('  Eco:', dict(Counter(grp.get(b,("?","?","?"))[1] for b in birds)))
    missing=[b for b in birds if b not in grp]
    if missing: print('  NOT IN GROUPING:', sorted(missing))
    print()

# canonical tables (final)
tables={
 '16S base (all)':'qiime2/16S/all/dada2/table.qza' if os.path.exists('qiime2/16S/all/dada2/table.qza') else 'dada2/table_16S_noControls.qza',
 '18S (excl_Aves)':'results/18S/all/tables/table_filtered_excl_Aves.qza',
 'MiFish PREY final':'qiime2/MiFish/all/dada2/table_MiFish_PREY_decontam_2026-07-10.qza',
 'cytB PREY final':'qiime2/cytb/all/dada2/table_cytB_PREY_decontam_2026-07-10.qza',
}
for name,t in tables.items():
    if os.path.exists(t):
        # usable floor: MiFish/cytB diet use read floors; report both all-present and usable
        allb=birds_in_qza(t,0)
        report(name+' (any reads)', allb)
        if 'MiFish' in name:
            report(name+' (>=100 prey reads, usable)', birds_in_qza(t,99))
        if 'cytB' in name:
            report(name+' (>=50 prey reads, usable)', birds_in_qza(t,49))
    else:
        print(f'MISSING TABLE: {t}\n')
