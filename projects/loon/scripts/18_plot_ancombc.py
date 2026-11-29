#!/usr/bin/env python3
"""
18_plot_ancombc.py
==================
Forest plot of ANCOM-BC differential-abundance results.

Reads an ancombc_summary.tsv (columns: taxon, LFC, SE, q) and draws a
horizontal forest plot of log-fold-changes with 95% CIs (LFC +/- 1.96*SE),
sorted with the most enriched taxon at the top.

Two output modes, mirroring run_all_figures.py's annotated/manuscript pair:

  ANNOTATED (default)        : title, q-value labels, n caption, full axis label.
                               For lab use and verification.
  MANUSCRIPT (--no-title)    : clean; significance shown only as asterisks.
                               For submission.

Reference / direction:
  Positive LFC = enriched in the POSITIVE group (default "Diseased").
  Negative LFC = enriched in the NEGATIVE group (default "Trauma").
  Set with --group-pos / --group-neg so the sign is always explicit.

Colour (Wong palette, matches 09/10):
  positive significant -> Wong blue   (#0072B2)
  negative significant -> Wong orange (#E69F00)
  trend (q_sig <= q < q_display) -> grey, open marker

Usage:
  python scripts/18_plot_ancombc.py \
      --summary results/16S/DvT/ancombc_DvT_refined/ancombc_summary.tsv \
      --outdir results/figures_annotated/16S/DvT \
      --output-stem 16S_DvT_ancombc_wong_annotated \
      --n-caption "n = 26 (13 Diseased / 13 Trauma)"

  # manuscript (clean) version:
  python scripts/18_plot_ancombc.py \
      --summary .../ancombc_summary.tsv \
      --outdir results/figures_manuscript/16S/DvT \
      --output-stem 16S_DvT_ancombc_wong --no-title

Author: written for S. Schade / MEED Lab loon project.
"""

import argparse
import logging
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(message)s")
log = logging.getLogger("ancombc")

# Wong colour-blind-safe palette (same hexes used across the figure scripts)
WONG = {
    "pos":   "#0072B2",   # blue   - enriched in positive group (Diseased)
    "neg":   "#E69F00",   # orange - enriched in negative group (Trauma)
    "trend": "#999999",   # grey   - sub-threshold trend
    "zero":  "#444444",
}

RANK_PREFIXES = ("d__", "p__", "c__", "o__", "f__", "g__", "s__")


def parse_label(taxon: str):
    """Return (display_label, is_genus) from a SILVA lineage string.

    Deepest named level wins. If genus is empty/unresolved, fall back to the
    family with a '(f.)' suffix so unclassified Enterobacteriaceae reads as
    'Enterobacteriaceae (f.)' rather than a blank.
    """
    parts = [p.strip() for p in str(taxon).split(";")]
    cleaned = []
    for p in parts:
        for pre in RANK_PREFIXES:
            if p.startswith(pre):
                p = p[len(pre):]
                break
        cleaned.append(p.strip().strip("_").strip())

    genus  = cleaned[5] if len(cleaned) > 5 else ""
    family = cleaned[4] if len(cleaned) > 4 else ""

    if genus:
        return genus, True                     # italicise genus
    if family:
        return f"{family} (f.)", False         # family-level, roman
    named = [c for c in cleaned if c]
    return (named[-1] if named else "Unclassified"), False


def stars(q: float) -> str:
    if q < 0.001:
        return "***"
    if q < 0.01:
        return "**"
    if q < 0.05:
        return "*"
    return ""


def load_summary(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    # tolerate capitalisation / naming variants
    lower = {c.lower(): c for c in df.columns}
    def col(*opts):
        for o in opts:
            if o in lower:
                return lower[o]
        raise KeyError(f"none of {opts} found in {list(df.columns)}")
    df = df.rename(columns={
        col("taxon", "feature", "id"): "taxon",
        col("lfc", "log2foldchange", "logfc"): "LFC",
        col("se", "std_err", "lfc_se"): "SE",
        col("q", "q_val", "qval", "padj", "q_value"): "q",
    })
    df["LFC"] = pd.to_numeric(df["LFC"], errors="coerce")
    df["SE"]  = pd.to_numeric(df["SE"],  errors="coerce")
    df["q"]   = pd.to_numeric(df["q"],   errors="coerce")
    return df.dropna(subset=["LFC", "SE", "q"])


def plot(df: pd.DataFrame, args) -> None:
    q_sig     = args.q_threshold
    q_display = args.q_display

    keep = df[df["q"] < q_display].copy()
    if keep.empty:
        log.warning("No taxa with q < %.3g; nothing to plot.", q_display)
        return

    keep["ci"] = 1.96 * keep["SE"]
    keep = keep.sort_values("LFC", ascending=True).reset_index(drop=True)

    labels, italics, colours, edges, fills = [], [], [], [], []
    for _, r in keep.iterrows():
        lab, is_genus = parse_label(r["taxon"])
        labels.append(lab)
        italics.append(is_genus)
        if r["q"] < q_sig:
            c = WONG["pos"] if r["LFC"] >= 0 else WONG["neg"]
            colours.append(c); edges.append(c); fills.append(c)
        else:  # trend
            colours.append(WONG["trend"]); edges.append(WONG["trend"]); fills.append("white")

    n = len(keep)
    y = np.arange(n)

    fig_h = max(2.2, 0.52 * n + 1.3)
    fig, ax = plt.subplots(figsize=(7.0, fig_h))

    ax.axvline(0, color=WONG["zero"], lw=1.0, ls="--", zorder=1)

    for i, (_, r) in enumerate(keep.iterrows()):
        ax.errorbar(r["LFC"], y[i], xerr=r["ci"], fmt="none",
                    ecolor=colours[i], elinewidth=1.8, capsize=3.5, zorder=2)
        ax.scatter(r["LFC"], y[i], s=78, facecolor=fills[i],
                   edgecolor=edges[i], linewidth=1.6, zorder=3)
        s = stars(r["q"])
        if s:  # asterisks sit just past the upper CI whisker
            ax.annotate(s, (r["LFC"] + r["ci"], y[i]),
                        xytext=(5, 0), textcoords="offset points",
                        va="center", ha="left", fontsize=11, color=colours[i])
        if not args.no_title:  # annotated mode prints the q-value
            ax.annotate(f"q = {r['q']:.3g}", (r["LFC"] + r["ci"], y[i]),
                        xytext=(24, 0), textcoords="offset points",
                        va="center", ha="left", fontsize=8, color="#555555")

    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    for tick, ital in zip(ax.get_yticklabels(), italics):
        tick.set_fontstyle("italic" if ital else "normal")

    xlabel = "log\u2082 fold change"
    if not args.no_title:
        xlabel += f"  ({args.group_pos} vs {args.group_neg})"
    ax.set_xlabel(xlabel)

    # symmetric-ish margins so the zero line reads as a reference
    xmax = float((keep["LFC"] + keep["ci"]).max())
    xmin = float((keep["LFC"] - keep["ci"]).min())
    pad = 0.20 * (xmax - xmin if xmax > xmin else 1.0)
    extra = 2.4 if not args.no_title else 1.1   # room for q-labels
    ax.set_xlim(xmin - pad, xmax + pad + extra)

    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", length=0)

    # directional cue at the enriched end
    if not args.no_title:
        ax.annotate(f"enriched in {args.group_pos} \u2192",
                    xy=(0.99, 1.02), xycoords="axes fraction",
                    ha="right", va="bottom", fontsize=9,
                    color=WONG["pos"], fontstyle="italic")
        ax.set_title(args.title or "ANCOM-BC differential abundance",
                     fontsize=12, pad=22, loc="left")
        if args.n_caption:
            ax.annotate(args.n_caption, xy=(0.0, 1.02),
                        xycoords="axes fraction", ha="left", va="bottom",
                        fontsize=8.5, color="#555555")

    fig.tight_layout()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    png = outdir / f"{args.output_stem}.png"
    svg = outdir / f"{args.output_stem}.svg"
    fig.savefig(png, dpi=300, bbox_inches="tight")
    fig.savefig(svg, bbox_inches="tight")
    plt.close(fig)
    log.info("  wrote %s", png)
    log.info("  wrote %s", svg)
    log.info("  plotted %d taxa (%d significant at q<%.3g)",
             n, int((keep["q"] < q_sig).sum()), q_sig)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--summary", required=True,
                   help="ancombc_summary.tsv (taxon, LFC, SE, q)")
    p.add_argument("--outdir", required=True)
    p.add_argument("--output-stem", required=True)
    p.add_argument("--no-title", action="store_true",
                   help="manuscript mode: drop title, q-labels, caption; asterisks only")
    p.add_argument("--q-threshold", type=float, default=0.05,
                   help="significance cutoff for colour/asterisks (default 0.05)")
    p.add_argument("--q-display", type=float, default=0.25,
                   help="include taxa up to this q as greyed trends (default 0.25)")
    p.add_argument("--group-pos", default="Diseased",
                   help="group enriched at positive LFC (default Diseased)")
    p.add_argument("--group-neg", default="Trauma",
                   help="group enriched at negative LFC (default Trauma)")
    p.add_argument("--title", default=None)
    p.add_argument("--n-caption", default=None,
                   help="e.g. 'n = 26 (13 Diseased / 13 Trauma)'")
    args = p.parse_args()

    summ = Path(args.summary)
    if not summ.exists():
        log.error("summary not found: %s", summ)
        return 1
    df = load_summary(summ)
    if df.empty:
        log.error("no usable rows in %s", summ)
        return 1
    plot(df, args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
