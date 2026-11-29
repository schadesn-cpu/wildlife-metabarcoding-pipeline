"""
Enterococcus by season -> Figure 2B (Common Loon 16S manuscript).
Run from project root: python scripts/make_enterococcus_figure.py
Styled to match 09c_visualize_diversity.py (Wong palette).

[FIG2B EDIT 2026-07] Changes from the AVIC-grant version, all to stop the boxplot
drifting from Figure 2A and to survive the June wrong-table clobber:
  1. TAXA_TSV -> the PRECLEAN 33-sample/474-genus table (the canonical *.tsv at that path
     was overwritten on Jun 19 with a 29-sample DvT subset that has no saltwater birds).
  2. META_TSV -> metadata_16S_ecoseason_merged.tsv, and SEASON_COL = 'EcoSeason'
     (ecological: Breeding/Freshwater_Nonbreeding/Saltwater). The old 'Season' column in the
     DvT metadata is METEOROLOGICAL (Fall/Winter/...) — wrong axis for this figure.
  3. COHORT LOCK to the Fig 2A Bray-Curtis artifact, so panel B == panel A by construction
     (n=25: 15/5/5; the lock artifact holds 26, but one bird has no EcoSeason label).
  4. TITLE removed for the manuscript (BMC: title lives in the legend, not the graphic).
Everything else (Wong palette, jitter seed, ylim, floor handling) is unchanged.
"""
import os
import re
import zipfile
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
from scipy import stats as scipy_stats

# === Paths ===
TAXA_TSV   = 'results/16S/all/taxonomy_refined/taxonomy_relabund_L6_16S.PRECLEAN.tsv'
META_TSV   = 'metadata/qiime/metadata_16S_ecoseason_merged.tsv'
SEASON_COL = 'EcoSeason'          # ecological season; NOT 'Season' (that column is meteorological)
OUT_DIR    = 'results/16S/figures'
os.makedirs(OUT_DIR, exist_ok=True)

# Cohort lock — the artifact behind Figure 2A. Set to '' to reproduce the old unlocked behavior.
COHORT_LOCK_QZA = 'qiime2/16S/rarefied_8000/season/diversity/core_metrics_depth8000/bray_curtis_distance_matrix.qza'
DRAW_TITLE      = False           # BMC: no in-graphic title

# === Wong 2011 colorblind-safe palette (matches lab visualization standard) ===
WONG_COLORS  = ["#0072B2", "#E69F00", "#009E73", "#CC79A7",
                "#56B4E9", "#D55E00", "#F0E442", "#000000"]
WONG_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]


# helpers ------------------------------------------------------------------------------
def tv_core(s):
    m = re.search(r'(TV?\d{5,6})', str(s), flags=re.I)
    return m.group(1).upper() if m else str(s).strip()

def sample_ids_from_qza(path):
    if not os.path.exists(path):
        raise FileNotFoundError(f"COHORT_LOCK_QZA not found: {path}")
    with zipfile.ZipFile(path) as z:
        hits = [n for n in z.namelist() if n.endswith('data/distance-matrix.tsv')]
        if not hits:
            raise ValueError(f"No distance-matrix.tsv inside {path}")
        with z.open(hits[0]) as fh:
            header = fh.readline().decode('utf-8').rstrip('\n').split('\t')
    return [h for h in header[1:] if h]
# --------------------------------------------------------------------------------------


# === Load taxonomy ===
taxa = pd.read_csv(TAXA_TSV, sep='\t')
print(f"Taxa table: {taxa.shape[0]} genera x {taxa.shape[1]-1} samples")

ent_row = taxa[taxa['Genus'] == 'Enterococcus']
assert len(ent_row) == 1, f"Expected 1 Enterococcus row, found {len(ent_row)}"
print("Found Enterococcus row.")

sample_cols = [c for c in taxa.columns if c != 'Genus']
df = pd.DataFrame({
    'sample_id_taxa': sample_cols,
    'enterococcus': ent_row[sample_cols].iloc[0].values
})

# Detect proportion vs percentage
if df['enterococcus'].max() <= 1.5:
    df['enterococcus_pct'] = df['enterococcus'] * 100
    print("Values were 0-1; converted to %.")
else:
    df['enterococcus_pct'] = df['enterococcus']
    print("Values already in %.")

# === Load metadata ===
meta = pd.read_csv(META_TSV, sep='\t', comment='#')
if 'sample-id' in meta.columns:
    meta = meta.rename(columns={'sample-id': 'sample_id'})
assert SEASON_COL in meta.columns, f"'{SEASON_COL}' not in {META_TSV}; has {list(meta.columns)}"
print(f"Metadata: {meta.shape[0]} rows | season column: {SEASON_COL}")

# === Sample ID matching (direct first, then fallbacks) ===
df['sample_id'] = df['sample_id_taxa']
n_match = df['sample_id'].isin(meta['sample_id']).sum()
print(f"Sample ID direct match: {n_match} of {len(df)}")

if n_match == 0:
    df['sample_id'] = df['sample_id_taxa'].str.replace(r'_S\d+$', '', regex=True)
    n_match = df['sample_id'].isin(meta['sample_id']).sum()
    print(f"Sample ID match after _S strip: {n_match} of {len(df)}")

if n_match == 0:
    df['sample_id'] = df['sample_id_taxa'].str.split('-').str[0]
    n_match = df['sample_id'].isin(meta['sample_id']).sum()
    print(f"Sample ID match after bird-ID-only strip: {n_match} of {len(df)}")

# === Merge ===
df = df.merge(meta[['sample_id', SEASON_COL]], on='sample_id', how='inner')
df = df.dropna(subset=[SEASON_COL])
print(f"\nMerged: n={len(df)} samples with both Enterococcus and {SEASON_COL}")

# === Cohort lock to the Figure 2A season artifact ===
if COHORT_LOCK_QZA:
    lock_core = {tv_core(i) for i in sample_ids_from_qza(COHORT_LOCK_QZA)}
    before = len(df)
    keep = df['sample_id_taxa'].map(tv_core).isin(lock_core) | df['sample_id'].map(tv_core).isin(lock_core)
    df = df[keep]
    print(f"Cohort lock ({os.path.basename(COHORT_LOCK_QZA)}): kept {len(df)}/{before} "
          f"= Figure 2A season cohort.")
    missing = lock_core - set(df['sample_id_taxa'].map(tv_core)) - set(df['sample_id'].map(tv_core))
    if missing:
        print(f"  [note] {len(missing)} locked IDs had no Enterococcus/{SEASON_COL} row: {sorted(missing)}"
              f"  (expected: 1 bird carries no EcoSeason label -> 26 lock / 25 ecological)")
else:
    print("[WARN] COHORT_LOCK_QZA empty -> unlocked (expect 15/6/6, NOT the Fig 2A cohort).")

print(f"\nPer-{SEASON_COL} Enterococcus relative abundance:")
print(df.groupby(SEASON_COL)['enterococcus_pct'].agg(['count', 'median', 'min', 'max']).round(3))

# === Figure ===
mpl.rcParams.update({
    'font.family': 'sans-serif', 'font.size': 11, 'axes.labelsize': 12,
    'axes.titlesize': 13, 'xtick.labelsize': 11, 'ytick.labelsize': 10,
})

seasons = ['Breeding', 'Freshwater_Nonbreeding', 'Saltwater']   # EcoSeason values
labels  = ['Breeding\n(freshwater)', 'Non-breeding\n(freshwater)', 'Non-breeding\n(saltwater)']

group_colors  = {g: WONG_COLORS[i]  for i, g in enumerate(seasons)}
group_markers = {g: WONG_MARKERS[i] for i, g in enumerate(seasons)}

FLOOR = 0.001
group_data, group_n = {}, {}
for g in seasons:
    vals = df[df[SEASON_COL] == g]['enterococcus_pct'].values
    group_data[g] = np.maximum(vals, FLOOR)
    group_n[g] = len(vals)

valid = [group_data[g] for g in seasons if len(group_data[g]) >= 2]
kw_stat, kw_p = scipy_stats.kruskal(*valid)
if kw_p < 0.001:
    p_label = f"Kruskal-Wallis  H = {kw_stat:.2f},  p < 0.001"
else:
    p_label = f"Kruskal-Wallis  H = {kw_stat:.2f},  p = {kw_p:.3f}"
if kw_p <= 0.05:
    p_label += "  *"

# reconciliation printout vs the locked legend
print("\n=== Figure 2B reconciliation (confirm against the legend before export) ===")
for g, lab in zip(seasons, labels):
    print(f"  {lab.replace(chr(10), ' '):28s} n={group_n[g]:2d}  median={np.median(group_data[g]):6.2f}%")
print(f"  TOTAL n={sum(group_n.values())}")
print(f"  {p_label}")
print("  legend currently says: Saltwater median 45.9%, Kruskal-Wallis p=0.028, cohort n=25")
if (group_n['Breeding'], group_n['Freshwater_Nonbreeding'], group_n['Saltwater']) == (15, 5, 5):
    print("  -> counts MATCH the legend (15/5/5) ✓  | update legend median/p to the values above")
else:
    print("  -> counts do NOT match 15/5/5 — check the lock artifact / season column before exporting")

# === Plot ===
fig, ax = plt.subplots(figsize=(8.5, 6.5))
positions = list(range(1, len(seasons) + 1))

bp = ax.boxplot(
    [group_data[g] for g in seasons], positions=positions, widths=0.45,
    patch_artist=True, notch=False,
    medianprops=dict(color="black", linewidth=2.2),
    whiskerprops=dict(color="#444", linewidth=1.1),
    capprops=dict(color="#444", linewidth=1.1),
    flierprops=dict(marker="", linestyle="none"),
    boxprops=dict(linewidth=1.1),
)
for patch, g in zip(bp["boxes"], seasons):
    patch.set_facecolor(group_colors[g]); patch.set_alpha(0.35); patch.set_edgecolor(group_colors[g])

np.random.seed(42)
for pos, g in zip(positions, seasons):
    vals = group_data[g]
    if len(vals) == 0:
        continue
    jitter = np.random.uniform(-0.20, 0.20, size=len(vals))
    ax.scatter(pos + jitter, vals, marker=group_markers[g], color=group_colors[g],
               s=85, zorder=5, edgecolors="white", linewidths=0.8, alpha=0.95)

ax.set_xticks(positions)
ax.set_xticklabels([f"{lab}\n(n={group_n[g]})" for lab, g in zip(labels, seasons)])
ax.set_yscale('log')
ax.set_ylim(FLOOR * 0.5, 300)
ax.set_ylabel('$\\it{Enterococcus}$ relative abundance (%)')

if DRAW_TITLE:
    ax.set_title('Gut $\\it{Enterococcus}$ enrichment in saltwater-resident Common Loons',
                 pad=14, fontweight='bold')

ax.text(0.5, 0.97, p_label, transform=ax.transAxes, ha='center', va='top',
        fontsize=10, style='italic', color="#000000" if kw_p <= 0.05 else "#555")
ax.text(0.99, 0.015, 'values <0.001% plotted at floor', transform=ax.transAxes,
        ha='right', va='bottom', fontsize=8, color='gray', style='italic')

ax.grid(True, alpha=0.45, axis='y', linestyle='--', linewidth=0.4, zorder=1)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.set_xlim(0.4, len(seasons) + 0.6)

plt.tight_layout()
out_png = f'{OUT_DIR}/enterococcus_by_season.png'
out_pdf = f'{OUT_DIR}/enterococcus_by_season.pdf'
out_svg = f'{OUT_DIR}/enterococcus_by_season.svg'
plt.savefig(out_png, dpi=300, bbox_inches='tight', facecolor='white')
plt.savefig(out_pdf, bbox_inches='tight', facecolor='white')
plt.savefig(out_svg, bbox_inches='tight', facecolor='white')
print(f"\nSaved:\n  {out_png}\n  {out_pdf}\n  {out_svg}")
