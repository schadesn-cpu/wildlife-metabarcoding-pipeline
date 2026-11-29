#!/usr/bin/env python3
"""Full completeness audit of the canonical metadata. For every bird, check every
column we bin on (Group/DvT, EcoSeason, AgeClass, Sex, COD_category). Flag blanks,
unexpected values, and confirm the bins are the intended ones. Run in project root."""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

f='metadata/metadata_16S_ageclass.tsv'
hdr=open(f).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(hdr)}
print("Canonical metadata:", f)
print("Columns:", hdr)
print()

BIN_COLS=['Disease_vs_Trauma','EcoSeason','AgeClass','Sex','COD_category']
rows=[]
for l in open(f).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']]) if 'TV' in ci else None
    if not tv: continue
    rows.append((tv,{col:(c[ci[col]] if col in ci and ci[col]<len(c) else '__MISSING__') for col in BIN_COLS}))
print(f"total birds: {len(rows)}")
print()

# blanks per bin column
print("=== COMPLETENESS (blanks per binning column) ===")
for col in BIN_COLS:
    if col not in ci:
        print(f"  {col}: COLUMN NOT IN FILE"); continue
    blanks=[tv for tv,r in rows if not str(r[col]).strip() or r[col]=='__MISSING__']
    print(f"  {col}: {'COMPLETE' if not blanks else str(len(blanks))+' BLANK -> '+str(blanks)}")
print()

# unique values per bin (so we can eyeball the bins are the intended ones)
from collections import Counter
print("=== BIN VALUES (are these the intended categories?) ===")
for col in BIN_COLS:
    if col not in ci: continue
    print(f"  {col}: {dict(Counter(r[col] for tv,r in rows))}")
print()

# cross-consistency: DvT vs COD_category
print("=== CROSS-CHECKS ===")
issues=[]
for tv,r in rows:
    dvt=str(r['Disease_vs_Trauma']).lower()
    cod=str(r['COD_category']).lower()
    if 'trauma' in dvt and cod in ('lead','parasitic','infectious'):
        issues.append(f"{tv}: Trauma but COD={r['COD_category']}")
    if 'disease' in dvt and cod in ('trauma',''):
        issues.append(f"{tv}: Disease but COD={r['COD_category']!r}")
print("  DvT vs COD contradictions:", issues if issues else "none")
