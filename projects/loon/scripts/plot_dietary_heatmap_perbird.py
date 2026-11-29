#!/usr/bin/env python3
"""
plot_dietary_heatmap_perbird.py  —  Supplementary per-bird dietary heatmap

Per-BIRD companion to the aggregated Figure 5 (17_plot_dietary_heatmap.py).
Rows = prey species (grouped by habitat band). Columns = individual birds,
grouped by ecological Season, with a Group (COD) band above. Filled cell =
detection (presence) for that bird; marker dots on the right show which marker
recovered each species.

Reads the CANONICAL pooled outputs (post metadata-canonicalization, MiFish >=1000):
    pooled_pa_matrix.tsv       species x birds (0/1)
    per_bird_marine_ratio.tsv  bird -> Season, Group
    taxonomy_by_season.tsv     species -> habitat, marker

Usage:
    python scripts/plot_dietary_heatmap_perbird.py \\
        --indir  results/multimarker/pooled/ \\
        --outdir results/figures_manuscript_v2/multimarker/ \\
        [--no-title]

Deps: pandas, numpy, matplotlib.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

# Wong 2011 palette
WONG = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73",
        "pink": "#CC79A7", "sky": "#56B4E9", "vermillion": "#D55E00",
        "yellow": "#F0E442", "black": "#000000", "grey": "#999999"}

SEASON_ORDER = ["Breeding", "Freshwater_Nonbreeding", "Saltwater", "Unknown"]
SEASON_LABELS = {"Breeding": "Breeding", "Freshwater_Nonbreeding": "FW Non-Breeding",
                 "Saltwater": "Saltwater", "Unknown": "Unassigned"}
SEASON_COLORS = {"Breeding": WONG["green"], "Freshwater_Nonbreeding": WONG["orange"],
                 "Saltwater": WONG["blue"], "Unknown": WONG["grey"]}
GROUP_COLORS = {"Diseased": WONG["vermillion"], "Trauma": WONG["sky"],
                "Marine": WONG["pink"], "Unknown": WONG["grey"]}

HABITAT_ORDER = ["Freshwater", "Anadromous", "Estuarine", "Marine",
                 "Marine/Anadromous", "Marine/Estuary"]
HABITAT_BAND = {"Freshwater": "#E6F2E6", "Anadromous": "#FBEFD9", "Estuarine": "#E4EEF6",
                "Marine": "#EDEDED", "Marine/Anadromous": "#F8E4DC", "Marine/Estuary": "#F0E4EF"}

MARKER_SYMBOLS = {"MiFish": "o", "cytb": "^", "18S_invert": "s"}
MARKER_COLORS = {"MiFish": WONG["blue"], "cytb": WONG["vermillion"], "18S_invert": WONG["green"]}
MARKER_LABELS = {"MiFish": "MiFish 12S", "cytb": "cytochrome b", "18S_invert": "18S rRNA gene (V9)"}

FILL = "#22394D"   # detection cell
DPI = 300


def load(indir: Path):
    pa = pd.read_csv(indir / "pooled_pa_matrix.tsv", sep="\t", index_col=0)
    meta = pd.read_csv(indir / "per_bird_marine_ratio.tsv", sep="\t", index_col=0)
    tax = pd.read_csv(indir / "taxonomy_by_season.tsv", sep="\t")
    return pa, meta, tax


def order_birds(pa: pd.DataFrame, meta: pd.DataFrame):
    """Order columns by Season (then Group) so bands are contiguous."""
    birds = list(pa.columns)
    info = []
    for b in birds:
        s = meta.loc[b, "Season"] if b in meta.index and pd.notna(meta.loc[b, "Season"]) else "Unknown"
        g = meta.loc[b, "Group"] if b in meta.index and pd.notna(meta.loc[b, "Group"]) else "Unknown"
        if s not in SEASON_ORDER:
            s = "Unknown"
        info.append((b, s, g))
    info.sort(key=lambda t: (SEASON_ORDER.index(t[1]), str(t[2])))
    return info  # list of (bird, season, group) in column order


def order_species(pa: pd.DataFrame, tax: pd.DataFrame):
    """Order rows by habitat band, then by total detections (desc)."""
    hab = dict(zip(tax["species"], tax["habitat"]))
    mrk = dict(zip(tax["species"], tax["marker"]))
    totals = pa.sum(axis=1)
    sp = []
    for s in pa.index:
        h = hab.get(s, "Marine")
        if h not in HABITAT_ORDER:
            h = "Marine"
        sp.append((s, h, mrk.get(s, "MiFish"), int(totals.get(s, 0))))
    sp.sort(key=lambda t: (HABITAT_ORDER.index(t[1]), -t[3], t[0]))
    return sp  # (species, habitat, marker, total)


def plot(indir: Path, outdir: Path, show_title: bool = True):
    pa, meta, tax = load(indir)
    cols = order_birds(pa, meta)
    rows = order_species(pa, tax)
    birds = [c[0] for c in cols]
    species = [r[0] for r in rows]
    nb, ns = len(birds), len(species)

    print(f"birds: {nb} | species: {ns}")
    from collections import Counter
    print("per-season bird counts:", dict(Counter(c[1] for c in cols)))
    unlabeled = [c[0] for c in cols if c[1] == "Unknown"]
    if unlabeled:
        print(f"  [note] unlabeled birds shown under 'Unassigned': {unlabeled}")

    cell = 0.32
    fig_w = max(9, nb * cell + 3.2)
    fig_h = max(7, ns * cell + 2.2)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    # habitat row bands (behind cells)
    row_h = {r[0]: r[1] for r in rows}
    for yi, sp in enumerate(species):
        y = ns - 1 - yi
        ax.add_patch(Rectangle((0, y), nb, 1, facecolor=HABITAT_BAND[row_h[sp]],
                               edgecolor="none", zorder=0))

    # detection cells
    for xi, b in enumerate(birds):
        for yi, sp in enumerate(species):
            if pa.loc[sp, b] >= 1:
                y = ns - 1 - yi
                ax.add_patch(Rectangle((xi + 0.08, y + 0.08), 0.84, 0.84,
                                       facecolor=FILL, edgecolor="none", zorder=2))

    # season + group bands on top
    def band(items, colormap, y0, h, labels=None):
        x = 0
        for key, grp in _runs(items):
            n = len(list(grp))
            ax.add_patch(Rectangle((x, y0), n, h, facecolor=colormap.get(key, WONG["grey"]),
                                   edgecolor="white", zorder=3))
            lab = (labels or {}).get(key, key)
            if n >= 2:
                ax.text(x + n / 2, y0 + h / 2, lab, ha="center", va="center",
                        color="white", fontsize=8, fontweight="bold", zorder=4)
            x += n
    band([c[2] for c in cols], GROUP_COLORS, ns + 0.15, 0.6)              # Group band
    band([c[1] for c in cols], SEASON_COLORS, ns + 0.85, 0.6, SEASON_LABELS)  # Season band

    # season separators (vertical lines between season blocks)
    x = 0
    for key, grp in _runs([c[1] for c in cols]):
        x += len(list(grp))
        ax.axvline(x, color="#555", lw=1.0, zorder=5)

    # marker dots on the right
    marker_of = {r[0]: r[2] for r in rows}
    for yi, sp in enumerate(species):
        y = ns - 1 - yi
        mk = marker_of[sp]
        ax.plot(nb + 0.6, y + 0.5, marker=MARKER_SYMBOLS.get(mk, "o"),
                color=MARKER_COLORS.get(mk, WONG["grey"]), ms=7, zorder=4, clip_on=False)

    ax.set_xlim(0, nb + 1.4)
    ax.set_ylim(0, ns + 1.5)
    ax.set_xticks([i + 0.5 for i in range(nb)])
    ax.set_xticklabels(birds, rotation=90, fontsize=6)
    ax.set_yticks([ns - 1 - i + 0.5 for i in range(ns)])
    ax.set_yticklabels([f"$\\it{{{s}}}$" if " " in s else s for s in species], fontsize=7)
    for sp_ in ("top", "right", "left", "bottom"):
        ax.spines[sp_].set_visible(False)
    ax.tick_params(length=0)

    # legends
    marker_handles = [Line2D([], [], marker=MARKER_SYMBOLS[m], color="none",
                             markerfacecolor=MARKER_COLORS[m], markeredgecolor=MARKER_COLORS[m],
                             markersize=8, label=MARKER_LABELS[m]) for m in MARKER_SYMBOLS]
    hab_handles = [Rectangle((0, 0), 1, 1, facecolor=HABITAT_BAND[h], label=h) for h in HABITAT_ORDER]
    leg1 = ax.legend(handles=marker_handles, title="Marker", loc="upper left",
                     bbox_to_anchor=(1.02, 1.0), frameon=False, fontsize=8, title_fontsize=9)
    ax.add_artist(leg1)
    ax.legend(handles=hab_handles, title="Habitat (row band)", loc="upper left",
              bbox_to_anchor=(1.02, 0.55), frameon=False, fontsize=8, title_fontsize=9)

    if show_title:
        ax.set_title("Per-bird multi-marker dietary detections\n"
                     "(MiFish 12S + cytochrome b + 18S rRNA gene V9)",
                     fontsize=12, pad=10)

    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "svg", "pdf"):
        out = outdir / f"dietary_detection_heatmap_perbird.{ext}"
        fig.savefig(out, dpi=DPI, bbox_inches="tight", facecolor="white")
        print(f"  saved {out}")
    plt.close(fig)


def _runs(seq):
    """Yield (value, group) for consecutive runs, preserving order."""
    import itertools
    return itertools.groupby(seq)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--no-title", action="store_true")
    a = ap.parse_args()
    plot(a.indir, a.outdir, show_title=not a.no_title)


if __name__ == "__main__":
    main()
