#!/usr/bin/env python3
"""Survey MiFish + cytB table files BEFORE archiving. Shows every table, its size,
and whether it's the canonical one (keep) or a stale/partial one (archive candidate).
Run on ron in project root. NOTHING is moved — this only reports."""
import os, glob

CANONICAL = {
 'qiime2/MiFish/all/dada2/table_MiFish_PREY_decontam_2026-07-10.qza',
 'qiime2/MiFish/all/dada2/table_MiFish_HOSTCLEAN_2026-07-09.qza',  # intermediate, keep
 'qiime2/MiFish/all/dada2/table.qza',  # BASE source, keep
 'qiime2/cytb/all/dada2/table_cytB_PREY_decontam_2026-07-10.qza',
 'qiime2/cytb/all/dada2/table_cytB_HOSTCLEAN_2026-07-09.qza',  # intermediate, keep
 'qiime2/cytb/all/dada2/table.qza',  # BASE source, keep
}

for marker,d in [('MiFish','qiime2/MiFish/all/dada2'),('cytB','qiime2/cytb/all/dada2')]:
    print(f"\n=== {marker}: {d} ===")
    if not os.path.isdir(d):
        print("  DIR MISSING"); continue
    for fn in sorted(glob.glob(f'{d}/table*.qza')):
        sz=os.path.getsize(fn)
        status='KEEP (canonical)' if fn in CANONICAL else 'archive candidate?'
        print(f"  [{status:20}] {os.path.basename(fn):55} {sz:>10,} B")

# also flag any diversity dirs built on diet markers (contaminated per registry)
print("\n=== diet-marker diversity dirs (contaminated if built pre-host-cleaning) ===")
for pat in ['qiime2/MiFish/**/core-metrics*','qiime2/MiFish/**/diversity*',
            'qiime2/cytb/**/core-metrics*','qiime2/cytb/**/diversity*',
            'qiime2/*/all/diversity/core-metrics-17000']:
    for p in glob.glob(pat, recursive=True):
        if os.path.isdir(p): print("  ", p)
print("\n(NOTHING moved. Confirm the archive candidates before we mv them.)")
