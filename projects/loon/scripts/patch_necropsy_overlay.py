#!/usr/bin/env python3
"""Patch 19_plot_18s_parasites_eco.py -> _nec.py to read an explicit per-bird
'necropsy_parasites' column (semicolon-joined category names) and outline exactly
those cells, instead of regex-matching a COD text field. Run in project root."""
import shutil, os, sys
SRC="scripts/19_plot_18s_parasites_eco.py"
DST="scripts/19_plot_18s_parasites_nec.py"
if not os.path.exists(SRC):
    print("ERROR: run from project root; can't find", SRC); sys.exit(1)
shutil.copy(SRC, DST)
s=open(DST).read()

# 1) In load_metadata, also capture the necropsy_parasites column into "COD" slot's place.
#    Simplest: repurpose --cod-col to point at 'necropsy_parasites', and change the
#    nec-flag logic to do exact category membership instead of regex.
# Find the nec-flag block and replace regex matching with explicit membership.
old_nec = '''    # necropsy flags per bird per group
    nec = {label: set() for label, _ in GROUPS}
    cod = md["COD"].str.lower()
    for label, pat in NEC_PATTERNS.items():
        for b in birds:
            if b in cod.index and re.search(pat, str(cod.get(b, ""))):
                nec[label].add(b)'''
new_nec = '''    # necropsy flags per bird per group — explicit membership from necropsy_parasites col
    nec = {label: set() for label, _ in GROUPS}
    codser = md["COD"].astype(str)  # here COD col = necropsy_parasites (semicolon-joined categories)
    for label, _ in GROUPS:
        for b in birds:
            if b in codser.index:
                named = [x.strip() for x in str(codser.get(b, "")).split(";") if x.strip()]
                # match by the short category key (first word of the display label)
                key = label.split(" ")[0]  # 'Coccidia','Trematoda','Haemosporida','Cestoda','Acanthocephala','Nematoda'
                if any(key.lower() in n.lower() or n.lower() in key.lower() for n in named):
                    nec[label].add(b)'''
if s.count(old_nec)==1:
    s=s.replace(old_nec,new_nec,1); print("nec-flag logic -> explicit membership ok")
else:
    print(f"nec block match {s.count(old_nec)} (expected 1) - check manually")

open(DST,"w").write(s)
print("wrote",DST)
