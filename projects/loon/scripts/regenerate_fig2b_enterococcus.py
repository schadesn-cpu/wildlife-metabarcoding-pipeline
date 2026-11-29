#!/usr/bin/env python3
"""
regenerate_fig2b_enterococcus.py  —  Common Loon 16S manuscript, Figure 2B

Regenerate the *Enterococcus* relative-abundance-by-season boxplot, LOCKED to the same
seasonal cohort as the Bray-Curtis PCoA in Figure 2A:

    n = 25   (Breeding 15 / Freshwater_Nonbreeding 5 / Saltwater 5)

WHY THIS EXISTS
---------------
The draft panel printed n = 15 / 6 / 6 (=27). That happens when the boxplot is built on
*every* season-labelled bird, whereas the PCoA used the depth-8000 rarefied cohort (which
drops one Freshwater_Nonbreeding + one Saltwater bird -> 25). This script locks the boxplot
to the PCoA cohort, so the figure and the locked legend agree.

It also prints the per-group median and the Kruskal-Wallis result, so you can confirm the
25-bird cohort reproduces the published values (Saltwater median 45.9%, KW p = 0.028). If it
reproduces them at 27 but not 25, that tells you the published numbers were computed on 27 and
it is the legend's "n=25" framing (not the figure) that needs the one-line clarification.

Run inside the qiime2-amplicon-2024.5 env on ron:
    python regenerate_fig2b_enterococcus.py

Deps: pandas, numpy, scipy, matplotlib  (all already in that env).
"""

from __future__ import annotations
import os, re, sys, zipfile, tempfile
import numpy as np
import pandas as pd
from scipy.stats import kruskal
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator

# ----------------------------------------------------------------------------------------
# CONFIG  — confirm these three against ron before running
# ----------------------------------------------------------------------------------------
RELABUND_TSV   = "./results/16S/all/taxonomy_refined/taxonomy_relabund_L6_16S.tsv"
SEASON_META    = "./metadata/qiime/metadata_16S.tsv"   # canonical season metadata
SEASON_COLUMN  = "EcoSeason"                            # draft legend said "colored by EcoSeason"

# Cohort lock: point this at the SEASONAL Bray-Curtis distance matrix (.qza) OR a plain
# text/tsv list of the 25 sample IDs. This guarantees the boxplot == the PCoA cohort.
# If left as "" the script runs on ALL season-labelled birds and warns loudly.
COHORT_LOCK    = "./qiime2/16S/rarefied_8000/Season/diversity/core_metrics_depth8000/bray_curtis_distance_matrix.qza"

GENUS          = "Enterococcus"
OUT_PREFIX     = "Figure2B_Enterococcus"
FLOOR_PCT      = 1e-3          # values below this are drawn at the floor on the log axis
DPI            = 400

# Expected season categories -> (display label, color, marker)
SEASON_STYLE = {
    "Breeding":                ("Breeding\n(freshwater)",     "#2E6FA7", "o"),
    "Freshwater_Nonbreeding":  ("Non-breeding\n(freshwater)", "#E0A100", "s"),
    "Saltwater":               ("Non-breeding\n(saltwater)",  "#2CA089", "^"),
}
ORDER = ["Breeding", "Freshwater_Nonbreeding", "Saltwater"]

# ----------------------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------------------
def norm_id(s: str) -> str:
    """Match relabund columns to metadata IDs even if one carries a suffix.
    Extract a TV##### core when present; otherwise return the trimmed string."""
    s = str(s).strip()
    m = re.search(r"(TV?\d{5,6})", s, flags=re.I)
    return m.group(1).upper().replace("TV", "TV") if m else s

def sample_ids_from_qza(path: str) -> list[str]:
    """Pull sample IDs from a QIIME2 DistanceMatrix .qza (data/distance-matrix.tsv header)."""
    with zipfile.ZipFile(path) as z:
        dm = [n for n in z.namelist() if n.endswith("data/distance-matrix.tsv")]
        if not dm:
            raise ValueError(f"No distance-matrix.tsv inside {path}; "
                             f"point COHORT_LOCK at a distance-matrix .qza or a sample-id list.")
        with z.open(dm[0]) as fh:
            header = fh.readline().decode("utf-8").rstrip("\n").split("\t")
        return [h for h in header[1:] if h]

def load_cohort_lock(path: str) -> set[str] | None:
    if not path:
        return None
    if path.endswith(".qza"):
        ids = sample_ids_from_qza(path)
    else:  # plain list or a tsv; take the first whitespace/comma/tab-delimited token per line
        ids = []
        with open(path) as fh:
            for ln in fh:
                tok = re.split(r"[\t, ]", ln.strip())[0]
                if tok and not tok.lower().startswith(("#", "sample", "id")):
                    ids.append(tok)
    return {norm_id(i) for i in ids}

# ----------------------------------------------------------------------------------------
# load Enterococcus per-bird %
# ----------------------------------------------------------------------------------------
tax = pd.read_csv(RELABUND_TSV, sep="\t", index_col=0)
# rows = taxonomy strings (L6), columns = samples. Find the Enterococcus genus row(s).
mask = tax.index.to_series().str.contains(rf"(?:^|;)\s*g__{GENUS}\b", case=False, regex=True) \
     | tax.index.to_series().str.fullmatch(GENUS, case=False)
if mask.sum() == 0:
    sys.exit(f"[FATAL] no genus row matching '{GENUS}' in {RELABUND_TSV}. "
             f"Check the taxonomy label format (expected '...;g__{GENUS}').")
ent = tax.loc[mask].sum(axis=0)                      # per-sample abundance (sum if >1 row)
# normalize to percent whether the table is 0-1 or 0-100
colsum = tax.sum(axis=0)
scale = 100.0 if colsum.median() <= 1.5 else 1.0
ent = ent * scale
ent.index = [norm_id(c) for c in ent.index]

# ----------------------------------------------------------------------------------------
# load season labels
# ----------------------------------------------------------------------------------------
meta = pd.read_csv(SEASON_META, sep="\t", dtype=str)
id_col = meta.columns[0]
if SEASON_COLUMN not in meta.columns:
    sys.exit(f"[FATAL] column '{SEASON_COLUMN}' not in {SEASON_META}. "
             f"Available: {list(meta.columns)}")
meta = meta[[id_col, SEASON_COLUMN]].copy()
meta[id_col] = meta[id_col].map(norm_id)
meta = meta[meta[SEASON_COLUMN].isin(ORDER)]
season = dict(zip(meta[id_col], meta[SEASON_COLUMN]))

# ----------------------------------------------------------------------------------------
# assemble + apply cohort lock
# ----------------------------------------------------------------------------------------
df = pd.DataFrame({"sample": ent.index, "pct": ent.values})
df["season"] = df["sample"].map(season)
df = df.dropna(subset=["season"])

lock = load_cohort_lock(COHORT_LOCK)
if lock is not None:
    before = len(df)
    df = df[df["sample"].isin(lock)]
    print(f"[cohort-lock] {COHORT_LOCK}\n  kept {len(df)}/{before} season-labelled birds "
          f"present in the PCoA cohort.")
    missing = lock - set(df["sample"])
    if missing:
        print(f"  [note] {len(missing)} locked IDs had no Enterococcus/season row: {sorted(missing)}")
else:
    print("[WARN] COHORT_LOCK empty -> using ALL season-labelled birds. "
          "Expect 15/6/6 (=27), NOT the PCoA's 25. Set COHORT_LOCK to match the legend.")

# ----------------------------------------------------------------------------------------
# report (self-verification against the locked legend)
# ----------------------------------------------------------------------------------------
groups = {g: df.loc[df.season == g, "pct"].values for g in ORDER}
ns = {g: len(v) for g, v in groups.items()}
print("\n=== per-group counts / medians ===")
for g in ORDER:
    ids = sorted(df.loc[df.season == g, "sample"])
    print(f"  {g:24s} n={ns[g]:2d}  median={np.median(groups[g]):6.2f}%   {ids}")
total = sum(ns.values())
print(f"  TOTAL n={total}")
print(f"  expected legend: Breeding 15 / Freshwater_Nonbreeding 5 / Saltwater 5  (n=25)")
if (ns.get('Breeding'), ns.get('Freshwater_Nonbreeding'), ns.get('Saltwater')) == (15, 5, 5):
    print("  -> MATCHES the locked legend ✓")
else:
    print("  -> does NOT match 15/5/5 — see counts above before exporting")

H, p = kruskal(*[groups[g] for g in ORDER])
print(f"\nKruskal-Wallis  H={H:.2f}  p={p:.3f}   "
      f"(legend: Saltwater median 45.9%, p=0.028)")

# ----------------------------------------------------------------------------------------
# plot  (BMC-ready: no in-graphic title, italic genus, log y, group n in labels)
# ----------------------------------------------------------------------------------------
plot_vals = {g: np.clip(v, FLOOR_PCT, None) for g, v in groups.items()}
fig, ax = plt.subplots(figsize=(6.2, 5.4))
positions = np.arange(len(ORDER))

bp = ax.boxplot([plot_vals[g] for g in ORDER], positions=positions, widths=0.55,
                patch_artist=True, showfliers=False, medianprops=dict(color="black", lw=2),
                whiskerprops=dict(color="0.3"), capprops=dict(color="0.3"),
                boxprops=dict(color="0.3"))
for patch, g in zip(bp["boxes"], ORDER):
    patch.set_facecolor(SEASON_STYLE[g][1]); patch.set_alpha(0.35)

rng = np.random.default_rng(0)
for i, g in enumerate(ORDER):
    label, color, marker = SEASON_STYLE[g]
    y = plot_vals[g]
    x = positions[i] + rng.uniform(-0.14, 0.14, size=len(y))
    ax.scatter(x, y, s=46, marker=marker, facecolor=color, edgecolor="white",
               linewidth=0.6, zorder=3)

ax.set_yscale("log")
ax.set_ylim(FLOOR_PCT * 0.7, 130)
ax.yaxis.set_major_locator(LogLocator(base=10))
ax.set_xticks(positions)
ax.set_xticklabels([f"{SEASON_STYLE[g][0]}\n(n={ns[g]})" for g in ORDER])
ax.set_ylabel(r"$\it{Enterococcus}$ relative abundance (%)", fontsize=12)
ax.axhline(FLOOR_PCT, color="0.7", lw=0.8, ls=":")
ax.text(0.99, 0.01, f"values <{FLOOR_PCT:g}% plotted at floor", transform=ax.transAxes,
        ha="right", va="bottom", fontsize=8, color="0.5", style="italic")
ax.text(0.5, 0.99, f"Kruskal-Wallis  H = {H:.2f},  p = {p:.3f}", transform=ax.transAxes,
        ha="center", va="top", fontsize=11, style="italic")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.tight_layout()

for ext in ("png", "svg", "pdf"):
    fig.savefig(f"{OUT_PREFIX}.{ext}", dpi=DPI, bbox_inches="tight")
print(f"\nwrote {OUT_PREFIX}.png / .svg / .pdf  (dpi={DPI})")
