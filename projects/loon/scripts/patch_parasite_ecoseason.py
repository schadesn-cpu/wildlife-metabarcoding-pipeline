#!/usr/bin/env python3
"""Patch 19_plot_18s_parasites.py -> _eco.py: change GROUP_ORDER + GCOL from the
stale Diseased/Trauma/Marine scheme to EcoSeason (Breeding / Freshwater non-breeding /
Wintering (saltwater)) with the Wong palette matching Figs 2-4 (gold/pink/blue).
Run in project root."""
import shutil, os, sys
SRC = "scripts/19_plot_18s_parasites.py"
DST = "scripts/19_plot_18s_parasites_eco.py"
if not os.path.exists(SRC):
    print("ERROR: run from project root; can't find", SRC); sys.exit(1)
shutil.copy(SRC, DST)
s = open(DST).read()

old_order = 'GROUP_ORDER = ["Diseased", "Trauma", "Marine"]'
new_order = ('GROUP_ORDER = ["Breeding", "Freshwater non-breeding", "Wintering (saltwater)"]')
old_col = 'GCOL = {"Diseased": "#D55E00", "Trauma": "#56B4E9", "Marine": "#CC79A7"}'
# Wong palette to match Figs 2-4: Breeding=gold, FW-nonbreeding=pink, Wintering=blue
new_col = ('GCOL = {"Breeding": "#E69F00", "Freshwater non-breeding": "#CC79A7", '
           '"Wintering (saltwater)": "#0072B2"}')

ok = True
if s.count(old_order) == 1:
    s = s.replace(old_order, new_order, 1); print("GROUP_ORDER -> EcoSeason ok")
else:
    print(f"GROUP_ORDER match {s.count(old_order)} (expected 1)"); ok = False
if s.count(old_col) == 1:
    s = s.replace(old_col, new_col, 1); print("GCOL -> Wong palette ok")
else:
    print(f"GCOL match {s.count(old_col)} (expected 1)"); ok = False

open(DST, "w").write(s)
print("wrote", DST, "| all edits ok:", ok)
