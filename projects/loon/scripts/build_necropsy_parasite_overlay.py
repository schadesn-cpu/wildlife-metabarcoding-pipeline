#!/usr/bin/env python3
"""Build a per-bird necropsy-parasite annotation for the Fig 5 overlay.
Maps COD necropsy diagnoses to parasite categories so the heatmap can outline
'named at necropsy' cells. Run in project root.
Output: metadata column mapping bird -> which parasite categories were named at necropsy."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

# necropsy keyword -> parasite figure category (matches GROUPS in the plot script)
KEYWORD_MAP = [
    (r'coccidi',                 'Coccidia'),
    (r'schistosom|tremat|fluke', 'Trematoda'),
    (r'malaria|plasmod|haemo',   'Haemosporida'),
    (r'cestod|tapeworm',         'Cestoda'),
    (r'acanthocephal',           'Acanthocephala'),
    (r'nematod|proventricular nematode|roundworm', 'Nematoda'),
]

f='metadata/metadata_16S_ageclass_CODfinal.tsv'
h=open(f).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(h)}
rows=[]
for l in open(f).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if not tv: continue
    sub=c[ci['COD_subcategory']] if 'COD_subcategory' in ci else ''
    det=c[ci['COD_detailed']] if 'COD_detailed' in ci else ''
    blob=(sub+' '+det).lower()
    named=[cat for pat,cat in KEYWORD_MAP if re.search(pat, blob)]
    if named:
        rows.append((tv, ';'.join(sorted(set(named))), det))

print("=== necropsy-named parasites per bird (for overlay) ===")
for tv,cats,det in rows:
    print(f"  {tv}: {cats:45} [{det}]")

# write an annotation TSV: sample-id, EcoSeason, necropsy_parasites
# (reuse the existing EcoSeason metadata, add the necropsy column)
src='metadata/qiime/metadata_18S_parasite_EcoSeason.tsv'
slines=open(src).read().splitlines()
shdr=slines[0].split('\t')
namemap={tv:cats for tv,cats,_ in rows}
out=['\t'.join(shdr+['necropsy_parasites'])]
for l in slines[1:]:
    c=l.split('\t'); tv=norm(c[0])
    out.append('\t'.join(c+[namemap.get(tv,'')]))
OUT='metadata/qiime/metadata_18S_parasite_EcoSeason_necropsy.tsv'
open(OUT,'w').write('\n'.join(out)+'\n')
print(f"\nwrote {OUT} with necropsy_parasites column ({len(rows)} birds annotated)")
