#!/usr/bin/env python3
"""
fig2_season_pcoa.py — Figure 2: 16S gut community structured by ecological season.
Two-panel Bray-Curtis PCoA:
  A) All birds (n=25), colored by EcoSeason (3 groups)
  B) Adults only (n=15), Breeding vs Saltwater (age-controlled)
Points + 95% confidence ellipses. Wong colorblind-safe palette. 300dpi PNG + SVG.

Reads QIIME2 PCoA .qza directly (no QIIME install needed).
Run in project root.
"""
import zipfile, io, re, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --- Wong 2011 colorblind-safe palette (matches 09_plot_diversity.py) ---
WONG = {
    "blue":"#0072B2","orange":"#E69F00","green":"#009E73","pink":"#CC79A7",
    "skyblue":"#56B4E9","vermillion":"#D55E00","yellow":"#F0E442","black":"#000000",
}
SEASON_COLORS = {
    "Breeding": WONG["orange"],              # golden/orange
    "Freshwater_Nonbreeding": WONG["pink"],  # distinct third color (Panel A only)
    "Saltwater": WONG["blue"],               # blue
}
SEASON_LABEL = {
    "Breeding":"Breeding",
    "Freshwater_Nonbreeding":"Freshwater\nnon-breeding",
    "Saltwater":"Wintering\n(saltwater period)",
}
FIGURE_DPI = 300

def norm(s):
    m=re.search(r"TV\d{5,6}", str(s).upper()); return m.group(0) if m else None

def read_pcoa(qza_path):
    """Extract PCoA coords + proportion explained from a QIIME2 pcoa_results.qza."""
    z = zipfile.ZipFile(qza_path)
    ordn = [n for n in z.namelist() if n.endswith("ordination.txt")][0]
    txt = z.read(ordn).decode("utf-8").splitlines()
    # Parse the ordination file (skbio OrdinationResults format)
    prop = None; coords = {}
    i = 0
    while i < len(txt):
        line = txt[i]
        if line.startswith("Proportion explained"):
            n = int(line.split("\t")[1])
            prop = [float(x) for x in txt[i+1].split("\t")[:n]]
            i += 2; continue
        if line.startswith("Site\t"):
            n = int(line.split("\t")[1])
            for j in range(i+1, i+1+n):
                parts = txt[j].split("\t")
                coords[parts[0]] = [float(x) for x in parts[1:]]
            i += 1+n; continue
        i += 1
    return coords, prop

def load_metadata(md_path, cols):
    hdr = open(md_path).readline().rstrip("\n").split("\t")
    ci = {k:i for i,k in enumerate(hdr)}
    out = {}
    for l in open(md_path).read().splitlines()[1:]:
        c = l.split("\t")
        if c[0].startswith("#"): continue
        out[c[0]] = {col:(c[ci[col]] if col in ci and ci[col]<len(c) else "") for col in cols}
    return out

def plot_panel(ax, coords, prop, meta, color_col, color_map, title, stats_txt, label_map=None, stats_loc="bottom-left"):
    # group points
    groups = {}
    for sid, xy in coords.items():
        tv = norm(sid)
        g = meta.get(sid, meta.get(tv, {})).get(color_col, "")
        if not g: continue
        groups.setdefault(g, []).append(xy[:2])
    for g in sorted(groups):
        pts = np.array(groups[g])
        col = color_map.get(g, WONG["black"])
        lab = (label_map or {}).get(g, g)
        # sample points
        ax.scatter(pts[:,0], pts[:,1], c=col, s=55, edgecolors="white",
                   linewidths=0.6, alpha=0.9, label=f"{lab} (n={len(pts)})", zorder=3)
        # centroid marker (large hollow diamond) — honest central tendency, no covariance balloon
        cx, cy = pts[:,0].mean(), pts[:,1].mean()
        ax.scatter([cx],[cy], marker="D", s=130, facecolors="none",
                   edgecolors=col, linewidths=2.2, zorder=4)
    pc1 = f"PC1 ({prop[0]*100:.1f}%)" if prop else "PC1"
    pc2 = f"PC2 ({prop[1]*100:.1f}%)" if prop else "PC2"
    ax.set_xlabel(pc1, fontsize=10); ax.set_ylabel(pc2, fontsize=10)
    ax.set_title(title, fontsize=12, fontweight="bold", pad=8)
    ax.axhline(0, color="#cccccc", lw=0.6, zorder=0)
    ax.axvline(0, color="#cccccc", lw=0.6, zorder=0)
    ax.tick_params(labelsize=8)
    # legend at bottom, stats box at top — no collision
    ax.legend(fontsize=8, frameon=True, loc="lower center", ncol=3,
              framealpha=0.9, bbox_to_anchor=(0.5, -0.30))
    # stats annotation box (top-left, clear of legend now)
    _loc = {
        "bottom-left":  (0.03, 0.03, "bottom", "left"),
        "bottom-right": (0.97, 0.03, "bottom", "right"),
        "top-left":     (0.03, 0.97, "top",    "left"),
        "top-right":    (0.97, 0.97, "top",    "right"),
    }[stats_loc]
    ax.text(_loc[0], _loc[1], stats_txt, transform=ax.transAxes, fontsize=8.5,
            va=_loc[2], ha=_loc[3], bbox=dict(boxstyle="round,pad=0.4",
            facecolor="white", edgecolor="#999999", alpha=0.75), zorder=6)
    for s in ["top","right"]: ax.spines[s].set_visible(False)

def main():
    root = Path(".")
    full_pcoa = root/"qiime2/diversity/core_metrics_16S/bray_curtis_pcoa_results.qza"
    adult_pcoa = root/"results_current_2026-07-13_ADULTS_BrvSw/16S/all/diversity/bray_curtis_adults_pcoa_results.qza"
    md = root/"metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv"

    for p in [full_pcoa, adult_pcoa, md]:
        if not p.exists():
            print(f"MISSING: {p}"); sys.exit(1)

    meta = load_metadata(md, ["EcoSeason","AgeClass","Group"])
    c_full, p_full = read_pcoa(full_pcoa)
    c_adult, p_adult = read_pcoa(adult_pcoa)

    fig, axes = plt.subplots(1, 2, figsize=(11, 5.8))
    plot_panel(axes[0], c_full, p_full, meta, "EcoSeason", SEASON_COLORS,
               "A  All birds (n=25)",
               "Bray-Curtis PERMANOVA\npseudo-F = 1.89, p = 0.005 **\nPERMDISP p = 0.205 (ns)",
               label_map=SEASON_LABEL, stats_loc="bottom-right")
    plot_panel(axes[1], c_adult, p_adult, meta, "EcoSeason", SEASON_COLORS,
               "B  Adults only (n=15)",
               "Bray-Curtis PERMANOVA\npseudo-F = 2.71, p = 0.006 **\nPERMDISP p = 0.108 (ns)",
               label_map=SEASON_LABEL, stats_loc="top-right")
    fig.suptitle("16S gut bacterial community structured by ecological season",
                 fontsize=13, fontweight="bold", y=0.98)
    fig.text(0.5, 0.005, "Significance: ** p\u22640.01, * p\u22640.05, ns = not significant; "
             "PERMDISP tests dispersion homogeneity (ns = compositional difference, not spread).",
             ha="center", fontsize=7.5, color="#555555")
    plt.subplots_adjust(bottom=0.22, top=0.86, wspace=0.22)
    outdir = root/"results_current_2026-07-13/figures"
    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ["png","svg"]:
        fig.savefig(outdir/f"Fig2_season_pcoa.{ext}", dpi=FIGURE_DPI)
    print(f"saved: {outdir}/Fig2_season_pcoa.png (+ .svg)")

if __name__ == "__main__":
    main()
