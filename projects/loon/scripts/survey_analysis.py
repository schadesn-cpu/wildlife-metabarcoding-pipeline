#!/usr/bin/env python3
"""Inventory all diversity/stats analyses on ron + their dates vs the metadata update.
Run in project root. Shows what exists, when it was made, and whether it predates
the metadata reconciliation (2026-07-10/11) = likely stale."""
import os, glob, time
from datetime import datetime

def mtime(p):
    return datetime.fromtimestamp(os.path.getmtime(p)).strftime('%Y-%m-%d %H:%M')

print("="*70)
print("ANALYSIS INVENTORY (16S is the diversity marker; others are PA)")
print("="*70)

# metadata files + their dates (to know the 'current' scheme date)
print("\n## METADATA files (dates matter — current scheme is newest):")
for f in sorted(glob.glob('metadata/**/*.tsv',recursive=True)):
    print(f"  {mtime(f)}  {f}")

# 16S diversity results
print("\n## 16S DIVERSITY outputs (the real diversity marker):")
for d in ['qiime2/diversity/core_metrics_16S']:
    if os.path.isdir(d):
        print(f"  DIR {d} (rarefied_table: {mtime(d+'/rarefied_table.qza') if os.path.exists(d+'/rarefied_table.qza') else 'none'})")
for f in sorted(glob.glob('qiime2/diversity/core_metrics_16S/*permanova*')+
                glob.glob('qiime2/diversity/core_metrics_16S/*significance*')+
                glob.glob('qiime2/diversity/core_metrics_16S/*group_sig*')+
                glob.glob('results/**/16S*permanova*',recursive=True)+
                glob.glob('results/**/*16S*group_sig*',recursive=True)):
    print(f"  {mtime(f)}  {f}")

# any DvT / season / cod specific result dirs
print("\n## DvT / SEASON / COD result files (any marker):")
for pat in ['**/*DvT*','**/*dvt*','**/*season*','**/*Season*','**/*ecoseason*','**/*EcoSeason*','**/*cod*permanova*','**/*COD*']:
    for f in glob.glob(pat, recursive=True):
        if os.path.isfile(f) and ('permanova' in f.lower() or 'adonis' in f.lower() or f.endswith('.qzv') or 'result' in f.lower() or f.endswith('.tsv')) and '_ARCHIVE' not in f:
            print(f"  {mtime(f)}  {f}")

# result markdown/summaries
print("\n## RESULT SUMMARY docs on ron:")
for f in sorted(glob.glob('**/*result*.md',recursive=True)+glob.glob('**/*RESULT*.md',recursive=True)+glob.glob('*.md')):
    if '_ARCHIVE' not in f:
        print(f"  {mtime(f)}  {f}")

# stats scripts available
print("\n## STATS SCRIPTS available:")
for f in sorted(glob.glob('scripts/*permanova*')+glob.glob('scripts/*diversity*')+glob.glob('scripts/*stats*')+glob.glob('scripts/*adonis*')):
    print(f"  {f}")
print("\n(Files dated BEFORE the newest metadata .tsv may be stale -> rerun.)")
