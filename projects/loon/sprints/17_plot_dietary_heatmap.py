#!/usr/bin/env python3
"""
17_plot_dietary_heatmap.py
==========================
Multi-marker dietary detection heatmap for the seasonal cohort.

Rows = prey species (35 in seasonal cohort), grouped by habitat:
    Freshwater → Anadromous → Estuarine → Marine →
    Marine/Anadromous → Marine/Estuary

Columns = birds (20 in seasonal cohort), grouped by ecological Season
(Breeding → Freshwater_Nonbreeding → Saltwater) then by mortality Group
(Diseased → Trauma → Marine).

Cells indicate species-level detection: filled = present, empty = absent.
Top annotation strips encode Season and Group per bird. Right-side
symbols indicate the marker that recovered each species:
    ● MiFish 12S
    ▲ cytochrome b
    ■ 18S V9 invertebrates

Inputs (all from 16_pooled_dietary_diversity.py outputs):
    pooled_pa_matrix.tsv          taxa × birds, 0/1 presence-absence
    taxonomy_by_season.tsv        species, habitat, marker, per-season n
    per_bird_marine_ratio.tsv     Season + Group + ratio per bird

Usage:
    python scripts/17_plot_dietary_heatmap.py \\
        --indir  results/multimarker/pooled/ \\
        --outdir results/multimarker/pooled/figures/
"""
from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Rectangle
import pandas as pd

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%H:%M:%S",
)
log = logging.getLogger(__name__)

# ─────────────────────────────────────────────────────────────────────────────
# Wong 2011 colorblind-safe palette
# ─────────────────────────────────────────────────────────────────────────────
WONG = {
    "blue":       "#0072B2",
    "orange":     "#E69F00",
    "green":      "#009E73",
    "sky":        "#56B4E9",
    "vermillion": "#D55E00",
    "purple":     "#CC79A7",
    "yellow":     "#F0E442",
    "black":      "#000000",
    "grey":       "#999999",
}

# ─────────────────────────────────────────────────────────────────────────────
# Layout constants
# ─────────────────────────────────────────────────────────────────────────────
HABITAT_ORDER = [
    "Freshwater",
    "Anadromous",
    "Estuarine",
    "Marine",
    "Marine/Anadromous",
    "Marine/Estuary",
]

# Light pastel backgrounds — derived from Wong colors at low alpha — so the
# bands are visually distinct but don't compete with cell ink
HABITAT_BG = {
    "Freshwater":         "#E5F4ED",   # pale green tint
    "Anadromous":         "#FDF1D9",   # pale yellow tint
    "Estuarine":          "#DDEFF9",   # pale sky tint
    "Marine":             "#DDE9F5",   # pale blue tint
    "Marine/Anadromous":  "#FAE3D6",   # pale orange tint
    "Marine/Estuary":     "#EFE3F0",   # pale purple tint
}

SEASON_ORDER = ["Breeding", "Freshwater_Nonbreeding", "Saltwater"]
SEASON_COLORS = {
    "Breeding":               WONG["green"],
    "Freshwater_Nonbreeding": WONG["orange"],
    "Saltwater":              WONG["blue"],
}
SEASON_LABELS = {
    "Breeding":               "Breeding (May–Aug)",
    "Freshwater_Nonbreeding": "FW Non-Breeding (Apr+Sep)",
    "Saltwater":              "Saltwater (Oct–Mar)",
}

GROUP_ORDER  = ["Diseased", "Trauma", "Marine"]
GROUP_COLORS = {
    "Diseased": WONG["vermillion"],
    "Trauma":   WONG["sky"],
    "Marine":   WONG["purple"],
}

MARKER_ORDER   = ["MiFish", "cytb", "18S_invert"]
MARKER_SYMBOLS = {
    "MiFish":     "o",       # circle
    "cytb":       "^",       # triangle
    "18S_invert": "s",       # square
}
MARKER_COLORS  = {
    "MiFish":     WONG["blue"],
    "cytb":       WONG["vermillion"],
    "18S_invert": WONG["green"],
}
MARKER_LABELS  = {
    "MiFish":     "MiFish 12S",
    "cytb":       "Cytochrome b",
    "18S_invert": "18S V9 (invertebrates)",
}

CELL_FILLED = "#2C3E50"   # dark slate for detected cells


# ─────────────────────────────────────────────────────────────────────────────
# Helpers
# ─────────────────────────────────────────────────────────────────────────────
def italicize(name: str) -> str:
    """
    Render species name in italics via matplotlib mathtext.

    Examples
    --------
    >>> italicize("Brevoortia tyrannus")
    '$\\\\mathit{Brevoortia\\\\ tyrannus}$'
    >>> italicize("Faxonius sp.")
    '$\\\\mathit{Faxonius}$ sp.'
    >>> italicize("Ammodytidae sp.")
    '$\\\\mathit{Ammodytidae}$ sp.'
    """
    if name.endswith(" sp."):
        prefix = name[:-4]
        return r"$\mathit{" + prefix + "}$ sp."
    if " " in name:
        return r"$\mathit{" + name.replace(" ", r"\ ") + "}$"
    return r"$\mathit{" + name + "}$"


def load_data(indir: Path) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    pa    = pd.read_csv(indir / "pooled_pa_matrix.tsv", sep="\t", index_col=0)
    tax   = pd.read_csv(indir / "taxonomy_by_season.tsv", sep="\t")
    ratio = pd.read_csv(indir / "per_bird_marine_ratio.tsv", sep="\t", index_col=0)
    log.info("Loaded pooled PA matrix: %d species × %d birds",
             pa.shape[0], pa.shape[1])
    log.info("Loaded taxonomy_by_season: %d species in seasonal cohort", len(tax))
    log.info("Loaded per_bird_marine_ratio: %d birds", len(ratio))
    return pa, tax, ratio


def compute_orderings(
    pa: pd.DataFrame,
    tax: pd.DataFrame,
    ratio: pd.DataFrame,
):
    """
    Return (species_order, species_info, bird_order, bird_info).

    species_order : list of species names in plot order (top to bottom)
    species_info  : DataFrame indexed by species with habitat + marker + total_n
    bird_order    : list of bird IDs in plot order (left to right)
    bird_info     : DataFrame indexed by bird with Season + Group
    """
    # ── Species: seasonal cohort, sorted by habitat → total_n desc → name ────
    tax = tax.copy()
    tax["habitat_rank"] = tax["habitat"].map(
        {h: i for i, h in enumerate(HABITAT_ORDER)}
    ).fillna(99).astype(int)
    tax = tax.sort_values(
        ["habitat_rank", "total_n", "species"],
        ascending=[True, False, True],
    )
    species_order = tax["species"].tolist()
    species_info  = tax.set_index("species")[["habitat", "marker", "total_n"]]

    # ── Birds: classified season + present in PA matrix, sorted Season→Group ─
    keep_birds = ratio["Season"].isin(SEASON_ORDER) & ratio.index.isin(pa.columns)
    birds = ratio.loc[keep_birds].copy()
    birds["season_rank"] = birds["Season"].map(
        {s: i for i, s in enumerate(SEASON_ORDER)}
    )
    birds["group_rank"] = birds["Group"].map(
        {g: i for i, g in enumerate(GROUP_ORDER)}
    ).fillna(99).astype(int)
    birds["bird_id"] = birds.index
    birds = birds.sort_values(
        ["season_rank", "group_rank", "bird_id"],
        ascending=[True, True, True],
    )
    bird_order = birds.index.tolist()
    bird_info  = birds[["Season", "Group"]]

    return species_order, species_info, bird_order, bird_info


# ─────────────────────────────────────────────────────────────────────────────
# Plotting components
# ─────────────────────────────────────────────────────────────────────────────
def _strip_off(ax):
    """Strip axis decorations for the annotation strips."""
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def plot_season_strip(ax, bird_info: pd.DataFrame):
    """Top strip showing Season per bird; season labels span their blocks."""
    n_birds = len(bird_info)
    for i, season in enumerate(bird_info["Season"]):
        ax.add_patch(Rectangle(
            (i, 0), 1, 1,
            facecolor=SEASON_COLORS.get(season, WONG["grey"]),
            edgecolor="white", linewidth=0.6,
        ))

    # Bracketed season labels
    seasons = bird_info["Season"].tolist()
    start = 0
    current = seasons[0] if seasons else None
    blocks = []
    for i, s in enumerate(seasons):
        if s != current:
            blocks.append((current, start, i))
            current = s
            start = i
    if seasons:
        blocks.append((current, start, n_birds))

    for season, s_start, s_end in blocks:
        center = (s_start + s_end) / 2
        ax.text(
            center, 0.5,
            SEASON_LABELS.get(season, season) + f"  (n={s_end - s_start})",
            ha="center", va="center", fontsize=8, color="white",
            fontweight="bold",
        )

    ax.set_xlim(0, n_birds)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Season", fontsize=9, rotation=0, ha="right", va="center",
                   labelpad=10)
    _strip_off(ax)


def plot_group_strip(ax, bird_info: pd.DataFrame):
    """Second strip showing Group per bird."""
    n_birds = len(bird_info)
    for i, group in enumerate(bird_info["Group"]):
        ax.add_patch(Rectangle(
            (i, 0), 1, 1,
            facecolor=GROUP_COLORS.get(group, WONG["grey"]),
            edgecolor="white", linewidth=0.6,
        ))
    ax.set_xlim(0, n_birds)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Group", fontsize=9, rotation=0, ha="right", va="center",
                   labelpad=10)
    _strip_off(ax)


def plot_main_heatmap(
    ax,
    pa_sub: pd.DataFrame,
    species_info: pd.DataFrame,
    bird_info: pd.DataFrame,
):
    """
    Main heatmap: habitat-band backgrounds, filled cells for detections,
    light grid, bold dividers between seasons and habitats.
    """
    species_list = pa_sub.index.tolist()
    bird_list    = pa_sub.columns.tolist()
    n_species = len(species_list)
    n_birds   = len(bird_list)
    matrix    = pa_sub.values

    # Habitat band backgrounds (zorder=0, behind everything)
    for habitat in HABITAT_ORDER:
        rows = [
            i for i, sp in enumerate(species_list)
            if species_info.loc[sp, "habitat"] == habitat
        ]
        if not rows:
            continue
        ax.add_patch(Rectangle(
            (0, min(rows)), n_birds, max(rows) - min(rows) + 1,
            facecolor=HABITAT_BG.get(habitat, "#FFFFFF"),
            edgecolor="none", zorder=0,
        ))

    # Detected-cell ink (zorder=2, above background and grid)
    for i in range(n_species):
        for j in range(n_birds):
            if matrix[i, j] == 1:
                ax.add_patch(Rectangle(
                    (j + 0.12, i + 0.12), 0.76, 0.76,
                    facecolor=CELL_FILLED, edgecolor="none", zorder=2,
                ))

    # Light grid (zorder=1, behind cells, above habitat bands)
    for x in range(n_birds + 1):
        ax.axvline(x, color="#D5D5D5", linewidth=0.3, zorder=1)
    for y in range(n_species + 1):
        ax.axhline(y, color="#D5D5D5", linewidth=0.3, zorder=1)

    # Bold dividers between seasons (vertical) and habitats (horizontal)
    seasons = bird_info["Season"].tolist()
    for j in range(1, n_birds):
        if seasons[j] != seasons[j - 1]:
            ax.axvline(j, color=WONG["black"], linewidth=1.4, zorder=3)
    habitats = [species_info.loc[sp, "habitat"] for sp in species_list]
    for i in range(1, n_species):
        if habitats[i] != habitats[i - 1]:
            ax.axhline(i, color=WONG["black"], linewidth=1.0, zorder=3)

    # Ticks & labels
    ax.set_xticks([j + 0.5 for j in range(n_birds)])
    ax.set_xticklabels(bird_list, rotation=90, fontsize=8)
    ax.set_yticks([i + 0.5 for i in range(n_species)])
    ax.set_yticklabels([italicize(s) for s in species_list], fontsize=8)

    ax.set_xlim(0, n_birds)
    ax.set_ylim(n_species, 0)  # invert: row 0 at top
    for s in ax.spines.values():
        s.set_linewidth(0.6)


def plot_marker_strip(ax, species_info: pd.DataFrame, species_order: list):
    """Right-side single-column strip: colored marker symbol per species."""
    n_species = len(species_order)
    for i, sp in enumerate(species_order):
        marker = species_info.loc[sp, "marker"]
        sym    = MARKER_SYMBOLS.get(marker, "?")
        color  = MARKER_COLORS.get(marker, WONG["grey"])
        ax.plot(0.5, i + 0.5, marker=sym, color=color, markerfacecolor=color,
                markeredgecolor=color, markersize=8, linestyle="None")
    ax.set_xlim(0, 1)
    ax.set_ylim(n_species, 0)
    _strip_off(ax)


def plot_legend(ax):
    """Stacked legend on the right edge: marker, season, group, habitat."""
    ax.axis("off")

    # Marker section (using line2d with markers)
    marker_handles = [
        mlines.Line2D(
            [], [], marker=MARKER_SYMBOLS[m], linestyle="None",
            markerfacecolor=MARKER_COLORS[m],
            markeredgecolor=MARKER_COLORS[m],
            markersize=8, label=MARKER_LABELS[m],
        )
        for m in MARKER_ORDER
    ]
    season_handles = [
        Rectangle((0, 0), 1, 1, facecolor=SEASON_COLORS[s],
                   label=SEASON_LABELS[s])
        for s in SEASON_ORDER
    ]
    group_handles = [
        Rectangle((0, 0), 1, 1, facecolor=GROUP_COLORS[g], label=g)
        for g in GROUP_ORDER
    ]
    habitat_handles = [
        Rectangle((0, 0), 1, 1, facecolor=HABITAT_BG[h],
                   edgecolor=WONG["grey"], linewidth=0.5, label=h)
        for h in HABITAT_ORDER
    ]

    leg_marker = ax.legend(
        handles=marker_handles, title="Marker",
        loc="upper left", bbox_to_anchor=(0.0, 1.00),
        frameon=False, fontsize=8, title_fontsize=9,
        handletextpad=0.6, labelspacing=0.4,
    )
    ax.add_artist(leg_marker)

    leg_season = ax.legend(
        handles=season_handles, title="Season",
        loc="upper left", bbox_to_anchor=(0.0, 0.78),
        frameon=False, fontsize=8, title_fontsize=9,
        handletextpad=0.6, labelspacing=0.4,
    )
    ax.add_artist(leg_season)

    leg_group = ax.legend(
        handles=group_handles, title="Group",
        loc="upper left", bbox_to_anchor=(0.0, 0.55),
        frameon=False, fontsize=8, title_fontsize=9,
        handletextpad=0.6, labelspacing=0.4,
    )
    ax.add_artist(leg_group)

    ax.legend(
        handles=habitat_handles, title="Habitat (row band)",
        loc="upper left", bbox_to_anchor=(0.0, 0.35),
        frameon=False, fontsize=8, title_fontsize=9,
        handletextpad=0.6, labelspacing=0.4,
    )


# ─────────────────────────────────────────────────────────────────────────────
# Main figure assembly
# ─────────────────────────────────────────────────────────────────────────────
def plot_heatmap(
    pa: pd.DataFrame,
    species_order: list,
    species_info: pd.DataFrame,
    bird_order: list,
    bird_info: pd.DataFrame,
    outdir: Path,
):
    """Assemble all components into one figure and save PNG + SVG."""
    pa_sub = pa.loc[species_order, bird_order]
    n_species = len(species_order)
    n_birds   = len(bird_order)

    # Figure sizing: cell dimensions tuned for ~A4-portrait-friendly output
    cell_w  = 0.34
    cell_h  = 0.24
    fig_w   = cell_w * n_birds + 5.8     # left labels + right marker + legend
    fig_h   = cell_h * n_species + 2.4   # top strips + bottom labels

    fig = plt.figure(figsize=(fig_w, fig_h))
    fig.patch.set_facecolor("white")

    # GridSpec: 3 rows × 3 cols.
    # Row heights:  Season strip, Group strip, Heatmap
    # Col widths:   Heatmap, Marker strip, Legend
    gs = GridSpec(
        nrows=3, ncols=3,
        figure=fig,
        height_ratios=[0.7, 0.7, n_species],
        width_ratios=[n_birds, 1.0, 4.0],
        hspace=0.08, wspace=0.06,
        left=0.20, right=0.97, top=0.94, bottom=0.10,
    )

    ax_season = fig.add_subplot(gs[0, 0])
    ax_group  = fig.add_subplot(gs[1, 0])
    ax_main   = fig.add_subplot(gs[2, 0])
    ax_marker = fig.add_subplot(gs[2, 1])
    ax_legend = fig.add_subplot(gs[:, 2])

    plot_season_strip(ax_season, bird_info)
    plot_group_strip(ax_group, bird_info)
    plot_main_heatmap(ax_main, pa_sub, species_info, bird_info)
    plot_marker_strip(ax_marker, species_info, species_order)
    plot_legend(ax_legend)

    # Title sits above everything
    fig.suptitle(
        "Multi-marker dietary detections in the seasonal cohort\n"
        f"({n_species} prey species × {n_birds} birds; "
        "MiFish 12S + cytochrome b + 18S V9 invertebrates)",
        fontsize=11, y=0.99,
    )

    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "svg"):
        out = outdir / f"dietary_detection_heatmap.{ext}"
        fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
        log.info("Saved: %s", out)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--indir", type=Path, required=True,
                    help="Directory containing the three input TSVs "
                         "(outputs of 16_pooled_dietary_diversity.py)")
    p.add_argument("--outdir", type=Path, required=True,
                    help="Directory to write the figure files")
    args = p.parse_args()

    pa, tax, ratio = load_data(args.indir)
    species_order, species_info, bird_order, bird_info = compute_orderings(
        pa, tax, ratio
    )

    log.info("Species in heatmap: %d", len(species_order))
    log.info("Birds in heatmap:   %d", len(bird_order))
    log.info("Birds dropped (no Season or absent from PA): %d",
             len(ratio) - len(bird_order))

    plot_heatmap(pa, species_order, species_info, bird_order, bird_info,
                  args.outdir)
    log.info("Done.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
