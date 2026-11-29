#!/usr/bin/env python3
"""Fix band-label collision in 19_plot_18s_parasites_eco.py: use short season labels
and drop the (n=X) from the band (goes to caption). Matches the Fig 3 fix approach.
Run in project root."""
import os, sys
p = "scripts/19_plot_18s_parasites_eco.py"
if not os.path.exists(p):
    print("ERROR: run from project root; can't find", p); sys.exit(1)
s = open(p).read()

# Replace the band-label text line: short display names, no (n=)
old = '''        ax.text(x0 + n / 2, nr + 0.4, f"{g} (n={n})", ha="center", va="center",
                fontsize=9, color="white", fontweight="bold")'''
new = '''        _SHORT = {"Breeding": "Breeding",
                  "Freshwater non-breeding": "FW non-breeding",
                  "Wintering (saltwater)": "Wintering"}
        ax.text(x0 + n / 2, nr + 0.4, _SHORT.get(g, g), ha="center", va="center",
                fontsize=9, color="white", fontweight="bold")'''

if s.count(old) == 1:
    s = s.replace(old, new, 1)
    open(p, "w").write(s)
    print("ok: band labels shortened + n= dropped (n's -> caption)")
else:
    print(f"SKIPPED: matched {s.count(old)}x (expected 1) — check manually")
    # try the pre-bandlabel-patch variant (still gated on no_title) just in case
    old2 = '''        if not args.no_title:
            ax.text(x0 + n / 2, nr + 0.4, f"{g} (n={n})", ha="center", va="center",
                    fontsize=9, color="white", fontweight="bold")'''
    if s.count(old2) == 1:
        s = s.replace(old2, new.replace("        _SHORT", "        _SHORT"), 1)
        open(p, "w").write(s)
        print("ok (variant): labels shortened + always draw")
