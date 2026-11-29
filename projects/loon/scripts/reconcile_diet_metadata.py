#!/usr/bin/env python3
"""Reconcile the diet (MiFish/cytB) metadata's season to canonical EcoSeason.
The diet metadata has a stale 'Season' column (e.g. TV230115 wrong, TV240106 blank).
Pull EcoSeason from canonical metadata_16S_ageclass_CODfinal.tsv by TVID.
Writes a new EcoSeason column (keeps old Season for provenance). Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# canonical EcoSeason (bare TV)
canon={}
cf='metadata/metadata_16S_ageclass_CODfinal.tsv'
ch=open(cf).readline().rstrip('\n').split('\t'); cci={k:i for i,k in enumerate(ch)}
for l in open(cf).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[cci['TV']])
    if tv: canon[tv]=c[cci['EcoSeason']]

for MD in ['metadata/qiime/metadata_MiFish.tsv','metadata/qiime/metadata_cytb.tsv']:
    import os
    if not os.path.exists(MD):
        print(f"(skip, not found: {MD})"); continue
    lines=open(MD).read().splitlines()
    hdr=lines[0].split('\t')
    if 'EcoSeason' in hdr:
        ei=hdr.index('EcoSeason'); new_hdr=hdr
    else:
        ei=len(hdr); new_hdr=hdr+['EcoSeason']
    out=['\t'.join(new_hdr)]
    changed=0; missing=[]
    for l in lines[1:]:
        c=l.split('\t')
        if c[0].startswith('#'):
            while len(c)<len(new_hdr): c.append('categorical')
            out.append('\t'.join(c)); continue
        tv=norm(c[0])
        val=canon.get(tv,'')
        if tv and not val: missing.append(tv)
        while len(c)<len(new_hdr): c.append('')
        c[ei]=val
        out.append('\t'.join(c))
    open(MD,'w').write('\n'.join(out)+'\n')
    from collections import Counter
    eco=[r.split('\t')[ei] for r in out[1:] if norm(r.split('\t')[0])]
    print(f"{MD}: EcoSeason reconciled -> {dict(Counter(eco))}")
    if missing: print(f"   MISSING canonical EcoSeason for: {missing}")
    # verify the spot-check birds
    for l in out[1:]:
        c=l.split('\t'); tv=norm(c[0])
        if tv in ('TV230115','TV240106','TV230048'):
            print(f"   check {tv}: {c[ei]}")

