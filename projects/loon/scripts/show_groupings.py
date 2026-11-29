import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

f='metadata/metadata_16S_ageclass.tsv'
hdr=open(f).readline().rstrip('\n').split('\t')

# show which columns look relevant
rel=[h for h in hdr if any(k in h.lower() for k in ['dvt','trauma','season','eco','marine','group','disease'])]
print('relevant columns found:', rel)
print()

idx={h:i for i,h in enumerate(hdr)}
# find DvT and EcoSeason columns robustly
dvt_col=None; eco_col=None
for h in hdr:
    hl=h.lower()
    if dvt_col is None and ('disease_vs' in hl or hl=='dvt'): dvt_col=h
    if eco_col is None and ('ecoseason' in hl or 'eco_season' in hl): eco_col=h
# fallbacks
if eco_col is None:
    for h in hdr:
        if 'season' in h.lower(): eco_col=h; break
print('using DvT column:', dvt_col)
print('using EcoSeason column:', eco_col)
print()

tv_i = idx.get('TV', 1)
rows=[]
for line in open(f).read().splitlines()[1:]:
    c=line.split('\t')
    tv=norm(c[tv_i])
    if not tv: continue
    d=c[idx[dvt_col]] if dvt_col else '?'
    e=c[idx[eco_col]] if eco_col else '?'
    rows.append((tv,d,e))

hdr_line = 'BIRD'.ljust(10)+str(dvt_col).ljust(20)+str(eco_col)
print(hdr_line)
print('-'*60)
for tv,d,e in sorted(rows):
    print(tv.ljust(10)+str(d).ljust(20)+str(e))

print()
print('total birds:', len(rows))
# tally the categories
from collections import Counter
print()
print('EcoSeason counts:', dict(Counter(e for _,_,e in rows)))
print('DvT counts:', dict(Counter(d for _,d,e in rows)))
# does "Marine" still appear anywhere?
marine=[tv for tv,d,e in rows if 'marine' in str(e).lower() or 'marine' in str(d).lower()]
print('birds still tagged Marine (should be none if reclassified):', marine)
