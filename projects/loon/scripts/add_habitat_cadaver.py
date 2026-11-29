#!/usr/bin/env python3
"""Add Habitat (freshwater vs marine) and check Cadaver Condition values in the
diversity metadata. Habitat: Saltwater->Marine; Breeding+FW_Nonbreeding->Freshwater.
Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

F='metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv'
lines=open(F).read().splitlines()
hdr=lines[0].split('\t'); ci={k:i for i,k in enumerate(hdr)}
si=ci['EcoSeason']
cci=ci.get('Cadaver Condition', ci.get('Cadaver_Condition'))

# show cadaver condition values first
import subprocess
subprocess.run(['qiime','tools','export','--input-path','qiime2/diversity/core_metrics_16S/rarefied_table.qza','--output-path','/tmp/rt'],capture_output=True)
subprocess.run(['biom','convert','-i','/tmp/rt/feature-table.biom','-o','/tmp/rt/ft.tsv','--to-tsv'],capture_output=True)
rare={norm(x) for x in open('/tmp/rt/ft.tsv').read().splitlines()[1].split('\t') if norm(x)}
from collections import Counter
if cci is not None:
    cad=[l.split('\t')[cci] for l in lines[1:] if norm(l.split('\t')[0]) in rare]
    print('Cadaver Condition values (rarefied 26):', dict(Counter(cad)))
else:
    print('No Cadaver Condition column found. Columns:', hdr)

# add Habitat
if 'Habitat' in hdr:
    hi=hdr.index('Habitat'); new_hdr=hdr
else:
    hi=len(hdr); new_hdr=hdr+['Habitat']
out=['\t'.join(new_hdr)]
for l in lines[1:]:
    c=l.split('\t')
    if c[0].startswith('#'):
        while len(c)<len(new_hdr): c.append('categorical')
        out.append('\t'.join(c)); continue
    eco=(c[si] if si<len(c) else '').strip()
    hab='Marine' if eco=='Saltwater' else ('Freshwater' if eco in ('Breeding','Freshwater_Nonbreeding') else '')
    while len(c)<len(new_hdr): c.append('')
    c[hi]=hab
    out.append('\t'.join(c))
open(F,'w').write('\n'.join(out)+'\n')
h2=out[0].split('\t'); hh={k:i for i,k in enumerate(h2)}
hab26=[c.split('\t')[hh['Habitat']] for c in out[1:] if norm(c.split('\t')[0]) in rare]
print('Habitat (rarefied 26):', dict(Counter(hab26)))
# also adults-only habitat
ai=hh['AgeClass']
hab_ad=[c.split('\t')[hh['Habitat']] for c in out[1:] if norm(c.split('\t')[0]) in rare and c.split('\t')[ai].strip().lower()=='adult']
print('Habitat (adults only):', dict(Counter(hab_ad)))
