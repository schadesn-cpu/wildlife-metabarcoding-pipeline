#!/usr/bin/env python3
"""Survey results/ + qiime2 diversity outputs by date vs the metadata-update cutoff.
Anything with grouping-dependent stats (PERMANOVA/group_sig/COD/DvT/Season figures)
dated BEFORE 2026-07-08 was computed on the OLD scheme -> archive candidate.
NOTHING moved — reports only. Run in project root."""
import os, glob
from datetime import datetime
CUTOFF=datetime(2026,7,8)  # metadata reconciliation date

def mt(p): return datetime.fromtimestamp(os.path.getmtime(p))

# grouping-dependent result patterns (these DEPEND on the metadata scheme)
patterns=[
 'results/**/*permanova*','results/**/*permdisp*','results/**/*group_sig*',
 'results/**/*DvT*','results/**/*COD*','results/**/*ancombc*',
 'results/**/*Season*','results/**/*season*','results/**/*EcoSeason*',
 'qiime2/**/diversity/**/*permanova*','qiime2/**/diversity/**/*permdisp*',
 'qiime2/diversity/core_metrics_16S/*permanova*',
]
stale=[]; current=[]
seen=set()
for pat in patterns:
    for f in glob.glob(pat, recursive=True):
        if not os.path.isfile(f) or f in seen or '_ARCHIVE' in f: continue
        seen.add(f)
        (stale if mt(f)<CUTOFF else current).append(f)

print(f"=== STALE (pre-{CUTOFF.date()}, OLD scheme) — {len(stale)} files ===")
# group by top dir for readability
from collections import Counter
byd=Counter('/'.join(f.split('/')[:3]) for f in stale)
for d,n in sorted(byd.items()): print(f"  {n:3} files under {d}/")
print(f"\n=== CURRENT (post-{CUTOFF.date()}) — {len(current)} files ===")
for f in sorted(current): print(f"  {f}")
print(f"\n=== grouping-independent (KEEP regardless): tables, rarefied, taxonomy .qza ===")
print("  (feature tables, rep-seqs, taxonomy, rarefied tables — NOT scheme-dependent, keep)")
