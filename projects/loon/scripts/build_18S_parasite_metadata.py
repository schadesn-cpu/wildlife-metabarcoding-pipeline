#!/usr/bin/env python3
"""Build a per-bird metadata for the 18S parasite heatmap (Fig 5), keyed by bare TV,
with EcoSeason (grouping) + COD (necropsy outline). All birds. Uses canonical.
Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

cf='metadata/metadata_16S_ageclass_CODfinal.tsv'
h=open(cf).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(h)}
# pretty EcoSeason labels for display
disp={'Breeding':'Breeding','Freshwater_Nonbreeding':'Freshwater non-breeding','Saltwater':'Wintering (saltwater)'}

out=['sample-id\tEcoSeason\tCOD']
seen=set()
for l in open(cf).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']]) if 'TV' in ci else norm(c[0])
    if not tv or tv in seen: continue
    seen.add(tv)
    eco=c[ci['EcoSeason']] if 'EcoSeason' in ci else ''
    eco=disp.get(eco,eco)
    cod=c[ci['COD_final']] if 'COD_final' in ci else (c[ci['COD_category']] if 'COD_category' in ci else '')
    out.append(f"{tv}\t{eco}\t{cod}")

OUT='metadata/qiime/metadata_18S_parasite_EcoSeason.tsv'
open(OUT,'w').write('\n'.join(out)+'\n')
from collections import Counter
ecos=[r.split('\t')[1] for r in out[1:]]
print('wrote',OUT)
print('birds:',len(out)-1)
print('EcoSeason:',dict(Counter(ecos)))
