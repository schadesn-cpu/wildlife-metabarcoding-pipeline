#!/usr/bin/env python3
"""
figS2_dvt_pcoa.py — Supplementary Figure S2: 16S gut community by cause of death.
Single-panel Bray-Curtis PCoA (same ordination as Fig 2 Panel A), colored by
Disease vs Trauma. Null foil to the significant seasonal signal.
  All birds (n=25): Disease 13, Trauma 12
  PERMANOVA pseudo-F = 1.37, p = 0.131 (ns)
Reuses the Fig 2 PCoA .qza + machinery. 300 dpi PNG + SVG. Run in project root.
"""
import zipfile, re, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Wong colorblind-safe — two distinct colors for Disease/Trauma
DVT_COLORS = {"Disease": "#009E73", "Trauma": "#762A83"}   # green / deep purple
DVT_MARKER = {"Disease": "o", "Trauma": "^"}   # circle / triangle — matches Fig 1 map
DVT_LABEL  = {"Disease": "Disease-associated", "Trauma": "Trauma-associated"}

FIGURE_DPI = 300

def norm(s):
    m = re.search(r"TV\d{5,6}", str(s).upper())
    return m.group(0) if m else None

def read_pcoa(qza_path):
    """Extract PCoA coords + proportion explained from a QIIME2 pcoa_results.qza.
    Parses the skbio OrdinationResults 'ordination.txt' format: sections are
    separated by blank lines, each headed by 'Name\\t<rows>\\t<cols>'."""
    z = zipfile.ZipFile(qza_path)
    ordn = [n for n in z.namelist() if n.endswith("ordination.txt")][0]
    txt = z.read(ordn).decode("utf-8").splitlines()
    prop = None; coords = {}
    i = 0
    while i < len(txt):
        line = txt[i]
        if line.startswith("Proportion explained\t"):
            nrows = int(line.split("\t")[1])
            # values are on the next non-empty line(s)
            vals = []
            j = i + 1
            while j < len(txt) and txt[j].strip():
                vals += [float(x) for x in txt[j].split("\t") if x.strip()]
                j += 1
            prop = vals
            i = j
            continue
        if line.startswith("Site\t"):
            nrows = int(line.split("\t")[1])
            for row in txt[i+1:i+1+nrows]:
                if not row.strip():
                    continue
                parts = row.split("\t")
                coords[parts[0]] = [float(x) for x in parts[1:] if x.strip()]
            i = i + 1 + nrows
            continue
        i += 1
    return coords, prop

def load_dvt(md_path, pcoa_ids):
    hdr = open(md_path).readline().rstrip("\n").split("\t")
    di = hdr.index("DvT")
    out = {}
    for l in open(md_path).read().splitlines()[1:]:
        f = l.split("\t")
        if f[0] in pcoa_ids:
            out[f[0]] = f[di].strip()
        # also key by normalized TV id as fallback
        tv = norm(f[0])
        if tv and f[di].strip():
            out.setdefault(tv, f[di].strip())
    return out

def main():
    root = Path(".")
    pcoa_path = root/"qiime2/diversity/core_metrics_16S/bray_curtis_pcoa_results.qza"
    md = root/"metadata/qiime/metadata_16S_diversity_current_2026-07-13.tsv"
    for p in [pcoa_path, md]:
        if not p.exists():
            print(f"MISSING: {p}"); sys.exit(1)

    coords, prop = read_pcoa(pcoa_path)
    dvt = load_dvt(md, set(coords.keys()))

    fig, ax = plt.subplots(figsize=(6.2, 5.8))

    groups = {}
    for sid, xy in coords.items():
        g = dvt.get(sid) or dvt.get(norm(sid))
        if not g: continue
        groups.setdefault(g, []).append(xy[:2])

    total = sum(len(v) for v in groups.values())
    assert total == 25, f"expected 25, got {total}: {[(g,len(v)) for g,v in groups.items()]}"
    for g in ["Disease", "Trauma"]:
        if g not in groups: continue
        pts = np.array(groups[g])
        col = DVT_COLORS[g]
        ax.scatter(pts[:,0], pts[:,1], c=col, s=55, edgecolors="white",
                   linewidths=0.6, alpha=0.9, marker=DVT_MARKER[g],
                   label=f"{DVT_LABEL[g]} (n={len(pts)})", zorder=3)
        cx, cy = pts[:,0].mean(), pts[:,1].mean()
        ax.scatter([cx],[cy], marker="D", s=130, facecolors="none",
                   edgecolors=col, linewidths=2.2, zorder=4)
    pc1 = f"PC1 ({prop[0]*100:.1f}%)" if prop else "PC1"
    pc2 = f"PC2 ({prop[1]*100:.1f}%)" if prop else "PC2"
    ax.set_xlabel(pc1, fontsize=10); ax.set_ylabel(pc2, fontsize=10)
    ax.set_title(f"16S gut community by cause of death (n={total})",
                 fontsize=12, fontweight="bold", pad=8)
    ax.axhline(0, color="#cccccc", lw=0.6, zorder=0)
    ax.axvline(0, color="#cccccc", lw=0.6, zorder=0)
    ax.tick_params(labelsize=8)
    ax.legend(fontsize=8.5, frameon=True, loc="lower center", ncol=2,
              framealpha=0.9, bbox_to_anchor=(0.5, -0.22))
    stats_txt = "Bray-Curtis PERMANOVA\npseudo-F = 1.37, p = 0.131 (ns)"
    ax.text(0.03, 0.97, stats_txt, transform=ax.transAxes, fontsize=8.5,
            va="top", ha="left", bbox=dict(boxstyle="round,pad=0.4",
            facecolor="white", edgecolor="#999999", alpha=0.95), zorder=6)
    for s in ["top","right"]: ax.spines[s].set_visible(False)

    plt.subplots_adjust(bottom=0.18, top=0.90)
    outdir = root/"results/current_supp_figs"
    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ["png","svg"]:
        fig.savefig(outdir/f"FigS2_dvt_pcoa.{ext}", dpi=FIGURE_DPI,
                    bbox_inches="tight", facecolor="white")
    print(f"Saved FigS2_dvt_pcoa.png/.svg | groups: " +
          ", ".join(f"{g} n={len(v)}" for g,v in groups.items()) +
          f" | total {total}")

if __name__ == "__main__":
    main()
