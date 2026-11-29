#!/usr/bin/env python3
"""Patch 19_plot_18s_parasites_eco.py so the season band LABELS always draw,
even in --no-title (manuscript) mode. Only the title/subtitle should be suppressed
by --no-title, not the band labels. Run in project root."""
import os, sys
p = "scripts/19_plot_18s_parasites_eco.py"
if not os.path.exists(p):
    print("ERROR: run from project root; can't find", p); sys.exit(1)
s = open(p).read()

# The band-label block is gated on `if not args.no_title:`. Make it unconditional.
old = '''        if not args.no_title:
            ax.text(x0 + n / 2, nr + 0.4, f"{g} (n={n})", ha="center", va="center",
                    fontsize=9, color="white", fontweight="bold")'''
new = '''        ax.text(x0 + n / 2, nr + 0.4, f"{g} (n={n})", ha="center", va="center",
                fontsize=9, color="white", fontweight="bold")'''

if s.count(old) == 1:
    s = s.replace(old, new, 1)
    open(p, "w").write(s)
    print("ok: season band labels now always draw (decoupled from --no-title)")
else:
    print(f"SKIPPED: band-label block matched {s.count(old)}x (expected 1) — check manually")
