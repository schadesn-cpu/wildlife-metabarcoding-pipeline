#!/usr/bin/env python3
"""If 16_pooled_dietary_diversity.py reads the old 'Season' column, copy the
reconciled 'EcoSeason' values into 'Season' so the script picks up correct
groupings without editing it. Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None
for MD in ['metadata/qiime/metadata_MiFish.tsv','metadata/qiime/metadata_cytb.tsv']:
    import os
    if not os.path.exists(MD): continue
    lines=open(MD).read().splitlines()
    hdr=lines[0].split('\t'); hi={k:i for i,k in enumerate(hdr)}
    if 'EcoSeason' not in hi or 'Season' not in hi:
        print(f"{MD}: missing EcoSeason or Season col, skip"); continue
    ei,si=hi['EcoSeason'],hi['Season']
    out=[lines[0]]
    for l in lines[1:]:
        c=l.split('\t')
        if c[0].startswith('#'): out.append(l); continue
        while len(c)<=max(ei,si): c.append('')
        c[si]=c[ei]   # Season <- EcoSeason
        out.append('\t'.join(c))
    open(MD,'w').write('\n'.join(out)+'\n')
    print(f"{MD}: Season column synced to EcoSeason")
