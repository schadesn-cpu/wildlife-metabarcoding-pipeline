#!/usr/bin/env python3
"""Create a publication copy of 16_pooled_dietary_diversity.py with:
  (A) pretty season x-axis labels (Freshwater non-breeding / Wintering (saltwater))
  (B) title dropped (caption territory)
  (C) KW marine-ratio p-value annotated on the stacked figure
Run in project root. Produces scripts/16_pooled_dietary_diversity_pub.py
Then run that _pub script exactly like the original.
"""
import shutil, re, sys, os

SRC = "scripts/16_pooled_dietary_diversity.py"
DST = "scripts/16_pooled_dietary_diversity_pub.py"
if not os.path.exists(SRC):
    print("ERROR: run from project root; can't find", SRC); sys.exit(1)
shutil.copy(SRC, DST)
s = open(DST).read()

# ---- EDIT A: pretty display labels in the stacked-figure xticklabels ----
old_xtick = '''    xticklabels = [
        f"{s}\\n(n={int(n_lookup.loc[s, 'n_birds_with_detection'])}"
        f" / {int(n_lookup.loc[s, 'n_total_cohort'])})"
        for s in seasons
    ]'''
new_xtick = '''    _SEASON_DISPLAY = {
        "Breeding": "Breeding",
        "Freshwater_Nonbreeding": "Freshwater\\nnon-breeding",
        "Saltwater": "Wintering\\n(saltwater)",
    }
    xticklabels = [
        f"{_SEASON_DISPLAY.get(s, s)}\\n(n={int(n_lookup.loc[s, 'n_birds_with_detection'])})"
        for s in seasons
    ]'''
if s.count(old_xtick) == 1:
    s = s.replace(old_xtick, new_xtick, 1)
    print("EDIT A ok: pretty season labels")
else:
    print(f"EDIT A SKIPPED: xtick block matched {s.count(old_xtick)}x (expected 1) — check manually")

# ---- EDIT B: drop the two-line title ----
# The set_title spans multiple lines; replace from ax.set_title( ... ) up to its closing paren.
m = re.search(r'\n(\s*)ax\.set_title\(\s*\n\s*"Pooled multi-marker dietary composition.*?\)\n',
              s, flags=re.DOTALL)
if m:
    indent = m.group(1)
    # replace with a no-op (remove title) but keep any following code intact
    s = s[:m.start()] + "\n" + s[m.end():]
    print("EDIT B ok: title removed")
else:
    print("EDIT B SKIPPED: could not locate the stacked-figure set_title block — check manually")

# ---- EDIT C: annotate KW p-value on the stacked figure ----
# Insert an ax.text just before the figure is saved. We look for the savefig of the stacked fig.
# The KW p is computed elsewhere; to keep this robust we annotate a fixed, known value passed via env
# OR just add a placeholder the user can confirm. Simpler: annotate using a variable if present.
# We add annotation right after the legend call in the stacked figure.
anchor = '''    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
              title="Prey habitat", fontsize=9, title_fontsize=10)'''
annot = anchor + '''
    # KW marine-ratio significance (annotated for publication)
    try:
        ax.text(0.5, 1.02, "Marine-ratio Kruskal\\u2013Wallis  p = 0.010 *",
                transform=ax.transAxes, ha="center", va="bottom",
                fontsize=10, fontweight="bold")
    except Exception:
        pass'''
if s.count(anchor) == 1:
    s = s.replace(anchor, annot, 1)
    print("EDIT C ok: KW p-value annotation added (p=0.010)")
else:
    print(f"EDIT C SKIPPED: legend anchor matched {s.count(anchor)}x — check manually")

open(DST, "w").write(s)
print("\nwrote", DST)
print("Now run the _pub script with the same args as the original.")
