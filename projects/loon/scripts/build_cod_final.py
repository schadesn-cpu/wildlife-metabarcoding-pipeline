#!/usr/bin/env python3
"""Add a clean COD_final column to canonical metadata:
  Lead / Parasitic_Infectious / Trauma / Other  (Marine->Trauma; Neoplasia+Unknown->Other;
  Parasitic+Infectious->Parasitic_Infectious). Keeps original COD_category for provenance.
  Records which TVIDs were originally Marine. No missingness. Run in project root.
Writes a NEW file (does not overwrite) + a provenance note.
"""
import re
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

F='metadata/metadata_16S_ageclass.tsv'
lines=open(F).read().splitlines()
hdr=lines[0].split('\t'); ci={k:i for i,k in enumerate(hdr)}
cod_i=ci['COD_category']; dvt_i=ci['Disease_vs_Trauma']

def cod_final(cod_cat, dvt):
    c=cod_cat.strip()
    if c=='Lead': return 'Lead'
    if c in ('Parasitic','Infectious'): return 'Parasitic_Infectious'
    if c in ('Marine','Trauma'): return 'Trauma'          # fold Marine -> Trauma
    if c in ('Other','Unknown'): return 'Other'           # neoplasia(Other)+Unknown -> Other
    # safety net: bin by DvT if COD_category is something unexpected
    return 'Trauma' if 'trauma' in dvt.lower() else 'Other'

# insert COD_final right after COD_category
new_hdr=hdr[:cod_i+1]+['COD_final']+hdr[cod_i+1:]
out=['\t'.join(new_hdr)]
marine_tvs=[]; tally={}
for l in lines[1:]:
    c=l.split('\t'); tv=norm(c[0])
    while len(c)<len(hdr): c.append('')
    cf=cod_final(c[cod_i], c[dvt_i])
    if c[cod_i].strip()=='Marine': marine_tvs.append(tv)
    tally[cf]=tally.get(cf,0)+1
    newrow=c[:cod_i+1]+[cf]+c[cod_i+1:]
    out.append('\t'.join(newrow))

OUT='metadata/metadata_16S_ageclass_CODfinal.tsv'
open(OUT,'w').write('\n'.join(out)+'\n')
print('wrote',OUT)
from collections import Counter
print('COD_final tally:', tally)
print('total:', sum(tally.values()))
print('originally-Marine TVIDs (now Trauma):', sorted(x for x in marine_tvs if x))

# provenance note
note=f"""# COD_final binning (2026-07-13)
Clean 4-way COD scheme for stats, derived from COD_category:
  Lead                 <- Lead
  Parasitic_Infectious <- Parasitic + Infectious (combined)
  Trauma               <- Trauma + Marine (Marine folded in)
  Other                <- Other(neoplasia) + Unknown (pooled)
Tally: {tally}
Originally-"Marine" TVIDs, now folded to Trauma (tracked for reference):
  {sorted(x for x in marine_tvs if x)}
Disease_vs_Trauma column already uses the folded scheme (Disease/Trauma).
COD_category (original) is retained unchanged for provenance.
"""
open('metadata/COD_final_provenance.md','w').write(note)
print('\nprovenance note -> metadata/COD_final_provenance.md')
