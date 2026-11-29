#!/usr/bin/env python3
"""
relabel_nematoda_acanth.py -- one-time patch to the COD evidence table.
Nematode/acanthocephalan 18S calls are relabeled to 'not_confirmable' because
the reference-matched sequences of these phyla in this dataset are free-living
or prey-associated (Tobrilus, Corynosoma), NOT the tissue parasites seen at
necropsy; and tissue-encysted forms (e.g. TV230084 granuloma) shed no luminal
rDNA. A bare 'no(0)' would be misread as 'looked and absent'. Everything else
(coccidia, cestoda, trematoda, malaria, schistosoma, N/A) is left untouched.
Also prepends a header comment documenting the 18S confirmation logic.
"""
import re, sys
f = sys.argv[1] if len(sys.argv) > 1 else "metadata/COD_evidence_streams.tsv"

HEADER_NOTE = (
"# 18S_PI_Confirmed legend: organism:YES(reads)=detected in gut lumen | "
"organism:not_confirmable=nematode/acanthocephalan 18S hits are free-living/prey "
"taxa (Tobrilus, Corynosoma), not the histological tissue parasite, so 18S cannot "
"adjudicate these -> necropsy-based | :N/A=fungal/viral, wrong marker | "
"no_18S_sample=bird absent from 18S table. Protozoa & cestode/trematode diagnoses "
"are 18S-corroborated; nematode/acanth retained as report-based.\n"
)

lines = open(f).read().splitlines(keepends=True)
# strip any prior header-note we may have added, to stay idempotent
lines = [ln for ln in lines if not ln.startswith("# 18S_PI_Confirmed legend")]

def fix_cell(cell):
    # cell like "nematoda:no(0); cestoda:YES(197936); trematoda:no(7)"
    parts = [p.strip() for p in cell.split(";") if p.strip()]
    out = []
    for p in parts:
        m = re.match(r"(nematoda|acanthocephala):(?:YES|no)\(\d+\)", p)
        if m:
            out.append(f"{m.group(1)}:not_confirmable")
        else:
            out.append(p)
    return "; ".join(out)

# find the 18S_PI_Confirmed column index from the header row
hdr = lines[0].rstrip("\n").split("\t")
ci = hdr.index("18S_PI_Confirmed")
new = [HEADER_NOTE, lines[0]]
for ln in lines[1:]:
    cols = ln.rstrip("\n").split("\t")
    if len(cols) > ci and cols[ci]:
        cols[ci] = fix_cell(cols[ci])
    new.append("\t".join(cols) + "\n")
open(f, "w").write("".join(new))
print("relabeled nematode/acanth calls -> not_confirmable; header note added")
