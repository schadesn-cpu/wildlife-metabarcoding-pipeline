#!/usr/bin/env python3
"""Check AgeClass for all 26 rarefied birds — flag any juvenile/chick that could
skew the community analysis. Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None
cur=['TV230007','TV230018','TV230045','TV230048','TV230050','TV230054','TV230062',
'TV230084','TV230115','TV230123','TV230124','TV240006','TV240037','TV240038','TV240041',
'TV240042','TV240048','TV240049','TV240050','TV240056','TV240059','TV240062','TV240069',
'TV240083','TV240106','TV250048']
f='metadata/metadata_16S_ageclass.tsv'
h=open(f).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(h)}
from collections import Counter
ages=[]
juv=[]
for l in open(f).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if tv in cur:
        ac=c[ci['AgeClass']] if 'AgeClass' in ci and ci['AgeClass']<len(c) else '?'
        eco=c[ci['EcoSeason']] if 'EcoSeason' in ci and ci['EcoSeason']<len(c) else '?'
        ages.append(ac)
        if ac and ('juv' in ac.lower() or 'chick' in ac.lower() or 'hatch' in ac.lower() or 'imm' in ac.lower()):
            juv.append((tv,ac,eco))
print('AgeClass distribution in the 26 rarefied birds:')
print(' ', dict(Counter(ages)))
print()
if juv:
    print('!! NON-ADULT birds in the diversity cohort:')
    for tv,ac,eco in juv: print(f'   {tv}: {ac} (EcoSeason {eco})')
else:
    print('No juveniles/chicks/immatures in the 26 — all adults.')
