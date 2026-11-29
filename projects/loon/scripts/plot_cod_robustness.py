#!/usr/bin/env python3
"""
plot_cod_robustness.py
======================
Multi-contrast ANCOM-BC forest plot showing that selected taxa (default:
Escherichia and unclassified Enterobacteriaceae) are enriched vs Trauma across
several cause-of-death groupings — the "the bloom reproduces across causes of
death" robustness figure.

Reads effect sizes straight from the ANCOM-BC outputs so it regenerates when the
stats are rerun. Two sources are combined:

  1. The full Diseased-vs-Trauma contrast, from the refined DvT ANCOM-BC summary
     (--dvt-summary  ->  ancombc_summary.tsv  with columns taxon, LFC, SE, q).

  2. The COD_broad sub-contrasts (Parasitic_Infectious vs Trauma, Lead vs Trauma),
     from the exported ANCOM-BC slices directory
     (--cod-export  ->  folder containing lfc_slice.csv, se_slice.csv, q_val_slice.csv,
      with COD_broad<level> columns, Trauma as reference).

Two output modes, mirroring run_all_figures.py's annotated/manuscript pair:
  ANNOTATED (default)      : title, "enriched vs Trauma" cue.
  MANUSCRIPT (--no-title)  : clean; significance as asterisks only.

95% CI = LFC +/- 1.96*SE.  Positive LFC = enriched vs the Trauma reference.

Usage:
  python scripts/plot_cod_robustness.py \
      --dvt-summary results/16S/ancombc_DvT_refined/ancombc_summary.tsv \
      --cod-export  results/16S/COD/ancombc_COD_broad_export \
      --outdir results/figures_annotated/16S/COD \
      --output-stem 16S_COD_robustness_ancombc_annotated

  python scripts/plot_cod_robustness.py ... --no-title \
      --outdir results/figures_manuscript/16S/COD \
      --output-stem 16S_COD_robustness_ancombc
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
from matplotlib.lines import Line2D

logging.basicConfig(level=logging.INFO, format="%(message)s")
log = logging.getLogger("cod_robust")

RANK_PREFIXES = ("d__", "p__", "c__", "o__", "f__", "g__", "s__")

# Wong colour-blind-safe palette; one marker per contrast
CONTRAST_STYLE = [
    {"key": "DVT",  "color": "#0072B2", "marker": "o"},   # blue circle
    {"key": "PI",   "color": "#009E73", "marker": "s"},   # green square
    {"key": "LEAD", "color": "#E69F00", "marker": "^"},   # orange triangle
]


def parse_label(taxon: str):
    """(display_label, is_genus) from a SILVA lineage string; family -> 'X (f.)'."""
    parts = [p.strip() for p in str(taxon).split(";")]
    cleaned = []
    for p in parts:
        for pre in RANK_PREFIXES:
            if p.startswith(pre):
                p = p[len(pre):]
                break
        cleaned.append(p.strip().strip("_").strip())
    genus = cleaned[5] if len(cleaned) > 5 else ""
    family = cleaned[4] if len(cleaned) > 4 else ""
    if genus:
        return genus, True
    if family:
        return f"{family} (f.)", False
    named = [c for c in cleaned if c]
    return (named[-1] if named else "Unclassified"), False


def stars(q: float) -> str:
    if q < 1e-3:
        return "***"
    if q < 1e-2:
        return "**"
    if q < 5e-2:
        return "*"
    return ""


def load_dvt_summary(path: Path) -> pd.DataFrame:
    """ancombc_summary.tsv -> DataFrame indexed by taxon with LFC, SE, q."""
    df = pd.read_csv(path, sep="\t")
    lower = {c.lower(): c for c in df.columns}
    def col(*opts):
        for o in opts:
            if o in lower:
                return lower[o]
        raise KeyError(f"none of {opts} in {list(df.columns)}")
    df = df.rename(columns={
        col("taxon", "feature", "id"): "taxon",
        col("lfc", "log2foldchange", "logfc"): "LFC",
        col("se", "std_err", "lfc_se"): "SE",
        col("q", "q_val", "qval", "padj", "q_value"): "q",
    }).set_index("taxon")
    for c in ("LFC", "SE", "q"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df[["LFC", "SE", "q"]]


def _read_slice(export: Path, name: str) -> pd.DataFrame:
    p = export / name
    if not p.exists():
        raise FileNotFoundError(f"missing slice: {p}")
    d = pd.read_csv(p)
    return d.set_index(d.columns[0])


def load_cod_contrast(export: Path, column: str) -> pd.DataFrame:
    """Pull one COD_broad<level> column from the lfc/se/q slices -> LFC, SE, q."""
    lfc = _read_slice(export, "lfc_slice.csv")
    se = _read_slice(export, "se_slice.csv")
    q = _read_slice(export, "q_val_slice.csv")
    if column not in lfc.columns:
        raise KeyError(
            f"contrast column '{column}' not found. Available: "
            f"{[c for c in lfc.columns if c != '(Intercept)']}")
    out = pd.DataFrame({"LFC": lfc[column], "SE": se[column], "q": q[column]})
    for c in ("LFC", "SE", "q"):
        out[c] = pd.to_numeric(out[c], errors="coerce")
    return out


def resolve_taxon(pattern: str, *frames) -> "str | None":
    """Find the single taxon id matching `pattern` across the provided frames."""
    candidates = set()
    for fr in frames:
        candidates.update(fr.index)
    # exact tail match first (e.g. ';g__Escherichia' or ';f__Enterobacteriaceae;__')
    exact = [t for t in candidates if str(t).endswith(pattern)]
    if exact:
        return sorted(exact, key=len)[0]
    sub = [t for t in candidates if pattern in str(t)]
    if sub:
        return sorted(sub, key=len)[0]
    return None


def build(args) -> int:
    dvt = load_dvt_summary(Path(args.dvt_summary))
    export = Path(args.cod_export)
    pi = load_cod_contrast(export, args.pi_column)
    lead = load_cod_contrast(export, args.lead_column)
    source = {"DVT": dvt, "PI": pi, "LEAD": lead}

    labels = {"DVT": args.dvt_label, "PI": args.pi_label, "LEAD": args.lead_label}
    names = {"DVT": args.dvt_name, "PI": args.pi_name, "LEAD": args.lead_name}

    # resolve each requested taxon to a single id present in the data
    taxa = []
    for pat in args.taxa:
        tid = resolve_taxon(pat, dvt, pi, lead)
        if tid is None:
            log.warning("  taxon pattern not found, skipping: %s", pat)
            continue
        taxa.append(tid)
    if not taxa:
        log.error("no requested taxa found in the inputs")
        return 1

    nr = len(taxa)
    fig_h = (1.05 * nr + 1.6) if not args.no_title else (1.05 * nr + 1.1)
    fig, ax = plt.subplots(figsize=(7.6, fig_h))
    ax.axvline(0, color="#444", lw=1.0, ls="--", zorder=1)

    yblock = 2.6
    offsets = {"DVT": +0.62, "PI": 0.0, "LEAD": -0.62}
    yticks, ylabels, italics = [], [], []
    xmax = 0.0

    for ti, tid in enumerate(taxa):
        ybase = (nr - 1 - ti) * yblock
        yticks.append(ybase)
        lab, ital = parse_label(tid)
        ylabels.append(lab)
        italics.append(ital)
        for st in CONTRAST_STYLE:
            k = st["key"]
            fr = source[k]
            if tid not in fr.index or pd.isna(fr.loc[tid, "LFC"]):
                continue
            lfc = float(fr.loc[tid, "LFC"]); se = float(fr.loc[tid, "SE"])
            qv = float(fr.loc[tid, "q"]); ci = 1.96 * se
            y = ybase + offsets[k]
            ax.errorbar(lfc, y, xerr=ci, fmt="none", ecolor=st["color"],
                        elinewidth=1.9, capsize=3.5, zorder=2)
            ax.scatter(lfc, y, s=66, color=st["color"], marker=st["marker"],
                       zorder=3, edgecolor="white", linewidth=0.8)
            s = stars(qv)
            if s:
                ax.annotate(s, (lfc + ci, y), xytext=(4, 0),
                            textcoords="offset points", va="center", ha="left",
                            fontsize=10, color=st["color"])
            xmax = max(xmax, lfc + ci)

    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels)
    for tick, ital in zip(ax.get_yticklabels(), italics):
        tick.set_fontstyle("italic" if ital else "normal")
    ax.set_ylim(-yblock * 0.55, (nr - 1) * yblock + yblock * 0.55)
    ax.set_xlabel("log\u2082 fold change vs Trauma")
    ax.set_xlim(-0.5, xmax + (0.6 if args.no_title else 0.8))
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", length=0)

    handles = [
        Line2D([0], [0], marker=st["marker"], color="white",
               markerfacecolor=st["color"], markeredgecolor="white",
               markersize=9, label=f"{names[st['key']]}  ({labels[st['key']]})")
        for st in CONTRAST_STYLE
    ]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.005),
              ncol=len(handles), frameon=False, fontsize=8.0,
              handletextpad=0.4, columnspacing=1.4)

    if not args.no_title:
        ax.annotate("enriched vs Trauma \u2192", xy=(0.99, 1.10),
                    xycoords="axes fraction", ha="right", va="bottom",
                    fontsize=9, fontstyle="italic", color="#0072B2")
        ax.set_title(args.title, fontsize=12, loc="left", pad=34,
                     fontweight="bold")

    fig.tight_layout()
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(outdir / f"{args.output_stem}.{ext}", dpi=300,
                    bbox_inches="tight")
    plt.close(fig)
    log.info("  wrote %s.{png,svg}", outdir / args.output_stem)
    log.info("  taxa plotted: %s", [parse_label(t)[0] for t in taxa])
    return 0


def main() -> int:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dvt-summary", required=True,
                   help="refined DvT ancombc_summary.tsv (taxon, LFC, SE, q)")
    p.add_argument("--cod-export", required=True,
                   help="dir with lfc_slice.csv / se_slice.csv / q_val_slice.csv")
    p.add_argument("--outdir", required=True)
    p.add_argument("--output-stem", required=True)
    p.add_argument("--no-title", action="store_true",
                   help="manuscript mode: drop title and the enriched cue")
    p.add_argument("--taxa", nargs="+",
                   default=["g__Escherichia", "f__Enterobacteriaceae;__"],
                   help="taxon match patterns (deepest-rank tail of the lineage)")
    p.add_argument("--pi-column",   default="COD_broadParasitic_Infectious")
    p.add_argument("--lead-column", default="COD_broadLead")
    p.add_argument("--dvt-name",  default="Diseased vs Trauma")
    p.add_argument("--pi-name",   default="Parasitic/Infectious vs Trauma")
    p.add_argument("--lead-name", default="Lead vs Trauma")
    p.add_argument("--dvt-label",  default="n=26")
    p.add_argument("--pi-label",   default="n=7 vs 16")
    p.add_argument("--lead-label", default="n=4 vs 16")
    p.add_argument("--title",
                   default="Enterobacteriaceae bloom reproduces across causes of death")
    args = p.parse_args()

    for pth in (args.dvt_summary, args.cod_export):
        if not Path(pth).exists():
            log.error("path not found: %s", pth)
            return 1
    return build(args)


if __name__ == "__main__":
    raise SystemExit(main())
