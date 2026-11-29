#!/usr/bin/env python3
"""Make a DISPLAY-ONLY copy of the adults taxonomy metadata with prettier EcoSeason
labels (underscore -> space, for the figure). Does NOT touch analysis metadata.
Run in project root."""
SRC='metadata/qiime/metadata_16S_ADULTS_taxonomy_2026-07-14.tsv'
OUT='metadata/qiime/metadata_16S_ADULTS_taxonomy_DISPLAY.tsv'
lines=open(SRC).read().splitlines()
hdr=lines[0].split('\t'); ci={k:i for i,k in enumerate(hdr)}
si=ci['EcoSeason']
label_map={
    'Freshwater_Nonbreeding':'Freshwater non-breeding',
    'Saltwater':'Wintering (saltwater)',
    'Breeding':'Breeding',
}
out=[lines[0]]
for l in lines[1:]:
    c=l.split('\t')
    if c[0].startswith('#'): out.append(l); continue
    if si<len(c) and c[si] in label_map:
        c[si]=label_map[c[si]]
    out.append('\t'.join(c))
open(OUT,'w').write('\n'.join(out)+'\n')
print('wrote',OUT)
print('EcoSeason labels remapped for display (underscore removed).')
print('group-order for plot: "Breeding" "Freshwater non-breeding" "Wintering (saltwater)"')
