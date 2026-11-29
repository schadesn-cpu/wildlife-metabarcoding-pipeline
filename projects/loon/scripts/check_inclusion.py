#!/usr/bin/env python3
"""Definitive check: is every bird accounted for across markers + grouping?
Run in project root. Shows which birds are IN each marker table and whether any
bird with a group assignment is missing from where it should appear."""
import re, subprocess, os
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# canonical grouping — every bird that HAS a Group/Season
grp={}
f='metadata/metadata_16S_ageclass.tsv'
hdr=open(f).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(hdr)}
for l in open(f).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if tv: grp[tv]=(c[ci['Disease_vs_Trauma']], c[ci['EcoSeason']])
print('birds WITH a group assignment (metadata_16S_ageclass):', len(grp))

def birds_in(qza, floor=0):
    subprocess.run(['qiime','tools','export','--input-path',qza,'--output-path','/tmp/ci'],capture_output=True)
    subprocess.run(['biom','convert','-i','/tmp/ci/feature-table.biom','-o','/tmp/ci/ft.tsv','--to-tsv'],capture_output=True)
    L=open('/tmp/ci/ft.tsv').read().splitlines()
    h=L[1].split('\t'); tot={}
    for l in L[2:]:
        fld=l.split('\t')
        for hh,v in zip(h[1:],fld[1:]):
            b=norm(hh)
            if b: tot[b]=tot.get(b,0)+float(v)
    subprocess.run(['rm','-rf','/tmp/ci'])
    return {b for b,r in tot.items() if r>floor}

tables={
 '16S (noControls)':'qiime2/dada2/table_16S_noControls.qza',
 '18S (excl_Aves)':'results/18S/all/tables/table_filtered_excl_Aves.qza',
 'MiFish PREY':'qiime2/MiFish/all/dada2/table_MiFish_PREY_decontam_2026-07-10.qza',
 'cytB PREY':'qiime2/cytb/all/dada2/table_cytB_PREY_decontam_2026-07-10.qza',
}
present={}
for name,t in tables.items():
    if os.path.exists(t):
        present[name]=birds_in(t,0)
        print(f'{name}: {len(present[name])} birds')
    else:
        print(f'{name}: TABLE MISSING ({t})')

# union of all birds seen in ANY marker
allseen=set()
for s in present.values(): allseen|=s
print()
print('UNION of birds in ANY marker table:', len(allseen))
print()
# any grouped bird missing from ALL markers?
grouped_never_sequenced = sorted(set(grp) - allseen)
print('birds WITH a group but in NO marker table (never sequenced / dropped everywhere):')
print('  ', grouped_never_sequenced if grouped_never_sequenced else 'NONE')
print()
# any bird in a marker but WITHOUT a group?
seen_no_group = sorted(allseen - set(grp))
print('birds in a marker table but WITHOUT a group assignment:')
print('  ', seen_no_group if seen_no_group else 'NONE')
print()
# per-bird presence matrix
print('=== per-bird presence across markers (of all grouped birds) ===')
print(f'{"BIRD":10} {"16S":4} {"18S":4} {"MiF":4} {"cytB":5}  DvT / Season')
for tv in sorted(grp):
    row=''
    marks=[]
    for name in ['16S (noControls)','18S (excl_Aves)','MiFish PREY','cytB PREY']:
        marks.append('Y' if tv in present.get(name,set()) else '.')
    d,s=grp[tv]
    print(f'{tv:10} {marks[0]:4} {marks[1]:4} {marks[2]:4} {marks[3]:5}  {d} / {s}')
