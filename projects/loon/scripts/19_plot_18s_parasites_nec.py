#!/usr/bin/env python3
"""
19_plot_18s_parasites.py
========================
Presence/absence grid of 18S GI-parasite detection vs. necropsy diagnosis.

Reads the collapsed 18S counts table and a metadata file, scores each parasite
group present/absent per bird at a read threshold, and draws a parasite-group x
bird grid with a marker on cells where necropsy independently named the parasite.

Data sources:
  --counts    results/18S/all/taxonomy/taxonomy_counts_L6_18S.tsv
              (QIIME collapsed FeatureTable; rows are L6 lineage strings,
               columns are sample IDs like TV230018-GI-18S_S1522_L002)
  --metadata  a TSV with one row per bird carrying the grouping column
              (default column 'Group': Diseased / Trauma / Marine) and a free-text
              cause-of-death column (default 'COD') used to flag necropsy parasites.

Parasite groups are matched from the L6 lineage by keyword (Eimeriida->Coccidia,
Trematoda, Cestoda, Acanthocephala, Haemosporida->Plasmodium, Nematoda). Necropsy
flags are parsed from the COD text (coccidi / schistos|trematod|fluke / acanth /
nematod / malaria|haemo|plasmod).

Two output modes, mirroring run_all_figures.py:
  ANNOTATED (default)     : title, explanatory subtitle, group-band labels.
  MANUSCRIPT (--no-title) : clean; legend + grid only.

Usage:
  python scripts/19_plot_18s_parasites.py \
      --counts   results/18S/all/taxonomy/taxonomy_counts_L6_18S.tsv \
      --metadata metadata/qiime/metadata_16S_cod.tsv \
      --outdir   results/figures_annotated_v2/18S/all \
      --output-stem 18S_parasite_detection_vs_necropsy_annotated

  python scripts/19_plot_18s_parasites.py ... --no-title \
      --outdir results/figures_manuscript_v2/18S/all \
      --output-stem 18S_parasite_detection_vs_necropsy
"""

import argparse
import logging
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Rectangle

logging.basicConfig(level=logging.INFO, format="%(message)s")
log = logging.getLogger("plot18s")

# parasite group -> (display label, lineage keyword(s) to sum)
GROUPS = [
    ("Coccidia (Eimeriidae)",     ["Eimeriida"]),
    ("Trematoda (Digenea)",       ["Trematoda"]),
    ("Haemosporida (Plasmodium)", ["Haemosporida"]),
    ("Cestoda",                   ["Cestoda"]),
    ("Acanthocephala",            ["Acanthocephala"]),
    ("Nematoda (free-living)",    ["Nematoda"]),
]
# necropsy COD keyword -> which group label it flags
NEC_PATTERNS = {
    "Coccidia (Eimeriidae)":     r"coccidi",
    "Trematoda (Digenea)":       r"schistos|trematod|fluke",
    "Haemosporida (Plasmodium)": r"malaria|haemo|plasmod",
    "Acanthocephala":            r"acanth",
    "Nematoda (free-living)":    r"nematod",
    "Cestoda":                   r"cestod|tapeworm",
}
GROUP_ORDER = ["Breeding", "Freshwater non-breeding", "Wintering (saltwater)"]
GCOL = {"Breeding": "#E69F00", "Freshwater non-breeding": "#CC79A7", "Wintering (saltwater)": "#0072B2"}
FILL, EMPTY, NECB = "#0072B2", "#EFEFEF", "#000000"


def bird_id(col: str) -> str:
    """TV230018-GI-18S_S1522_L002 -> TV230018."""
    m = re.match(r"(TV\d+)", str(col))
    return m.group(1) if m else str(col)


def load_counts(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", index_col=0)
    df.columns = [bird_id(c) for c in df.columns]
    if df.columns.duplicated().any():        # collapse re-sequenced samples
        df = df.T.groupby(level=0).sum().T
    return df


def group_counts(counts: pd.DataFrame, keywords) -> pd.Series:
    mask = counts.index.to_series().apply(
        lambda r: any(k in str(r) for k in keywords))
    rows = counts[mask.values]
    if rows.empty:
        return pd.Series(0, index=counts.columns)
    return rows.sum(axis=0)


def load_metadata(path: Path, group_col: str, cod_col: str) -> pd.DataFrame:
    md = pd.read_csv(path, sep="\t", dtype=str)
    idc = md.columns[0]
    md[idc] = md[idc].apply(bird_id)
    md = md[~md[idc].str.startswith("#")].drop_duplicates(idc).set_index(idc)
    keep = {}
    keep["grp"] = md[group_col] if group_col in md.columns else pd.Series("Unknown", index=md.index)
    keep["COD"] = md[cod_col].fillna("") if cod_col in md.columns else pd.Series("", index=md.index)
    return pd.DataFrame(keep)


def build(args) -> int:
    counts = load_counts(Path(args.counts))
    md = load_metadata(Path(args.metadata), args.group_col, args.cod_col)

    birds = [b for b in counts.columns if b in md.index]
    missing = [b for b in counts.columns if b not in md.index]
    if missing:
        log.warning("  %d count columns absent from metadata (placed as Unknown): %s",
                    len(missing), missing[:6])
        for b in missing:
            md.loc[b] = {"grp": "Unknown", "COD": ""}
        birds = list(counts.columns)

    # presence/absence per group
    pa = {}
    for label, kws in GROUPS:
        gc = group_counts(counts, kws)
        pa[label] = (gc >= args.threshold)
    # necropsy flags per bird per group — explicit membership from necropsy_parasites col
    nec = {label: set() for label, _ in GROUPS}
    codser = md["COD"].astype(str)  # here COD col = necropsy_parasites (semicolon-joined categories)
    for label, _ in GROUPS:
        for b in birds:
            if b in codser.index:
                named = [x.strip() for x in str(codser.get(b, "")).split(";") if x.strip()]
                # match by the short category key (first word of the display label)
                key = label.split(" ")[0]  # 'Coccidia','Trematoda','Haemosporida','Cestoda','Acanthocephala','Nematoda'
                if any(key.lower() in n.lower() or n.lower() in key.lower() for n in named):
                    nec[label].add(b)

    grp = {b: (md.loc[b, "grp"] if b in md.index else "Unknown") for b in birds}
    order = [b for g in GROUP_ORDER for b in birds if grp[b] == g]
    order += [b for b in birds if grp[b] not in GROUP_ORDER]
    present_groups = [g for g in GROUP_ORDER if any(grp[b] == g for b in order)]

    nr, nc = len(GROUPS), len(order)
    fig, ax = plt.subplots(figsize=(max(11.0, nc * 0.38),
                                    4.7 if not args.no_title else 4.1))
    pos = {b: i for i, b in enumerate(order)}
    for ri, (label, _) in enumerate(GROUPS):
        y = nr - 1 - ri
        for b in order:
            det = bool(pa[label].get(b, False))
            ax.add_patch(Rectangle((pos[b], y), 1, 1,
                         facecolor=FILL if det else EMPTY,
                         edgecolor="white", lw=0.5, zorder=1))
            if b in nec[label]:
                ax.add_patch(Rectangle((pos[b] + 0.06, y + 0.06), 0.88, 0.88,
                             fill=False, edgecolor=NECB, lw=2.0, zorder=3))
    # group bands
    x0 = 0
    for g in present_groups:
        n = sum(1 for b in order if grp[b] == g)
        ax.add_patch(Rectangle((x0, nr + 0.15), n, 0.5, facecolor=GCOL.get(g, "#999"),
                     edgecolor="white", zorder=2))
        _SHORT = {"Breeding": "Breeding",
                  "Freshwater non-breeding": "FW non-breeding",
                  "Wintering (saltwater)": "Wintering"}
        ax.text(x0 + n / 2, nr + 0.4, _SHORT.get(g, g), ha="center", va="center",
                fontsize=9, color="white", fontweight="bold")
        ax.axvline(x0, color="#888", lw=1.0, zorder=4)
        x0 += n
    ax.axvline(x0, color="#888", lw=1.0, zorder=4)

    ax.set_xlim(0, nc); ax.set_ylim(0, nr + 0.75)
    ax.set_yticks([nr - 1 - i + 0.5 for i in range(nr)])
    ax.set_yticklabels([g[0] for g in GROUPS], fontsize=10)
    ax.set_xticks([i + 0.5 for i in range(nc)])
    ax.set_xticklabels([b.replace("TV", "") for b in order], rotation=90, fontsize=6.5)
    for s in ["top", "right", "left", "bottom"]:
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)

    leg = [Rectangle((0, 0), 1, 1, facecolor=FILL, edgecolor="white",
                     label=f"18S detected (\u2265{args.threshold} reads)"),
           Rectangle((0, 0), 1, 1, facecolor=EMPTY, edgecolor="white", label="not detected"),
           Rectangle((0, 0), 1, 1, fill=False, edgecolor=NECB, lw=2.0, label="named at necropsy")]
    ax.legend(handles=leg, loc="upper left", bbox_to_anchor=(1.005, 1.0),
              frameon=False, fontsize=8.5, handlelength=1.3)

    if not args.no_title:
        ax.set_title("18S GI parasite detection vs. necropsy diagnosis",
                     fontsize=13, loc="left", pad=30, fontweight="bold")
        ax.text(0, nr + 1.15,
                "black outline + fill = molecular confirmation of necropsy; "
                "fill alone = subclinical carriage; outline alone = necropsy-only "
                "(tissue helminth, not luminal)",
                fontsize=7.8, color="#555", va="bottom")

    fig.tight_layout()
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(outdir / f"{args.output_stem}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    log.info("  wrote %s.{png,svg}", outdir / args.output_stem)
    for label, _ in GROUPS:
        log.info("    %-26s detected %2d/%d   necropsy-named %d",
                 label, int(pa[label].reindex(order).fillna(False).sum()),
                 len(order), len(nec[label]))
    return 0


def main() -> int:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--counts", required=True,
                   help="taxonomy_counts_L6_18S.tsv (collapsed FeatureTable)")
    p.add_argument("--metadata", required=True,
                   help="TSV with grouping + COD columns (one row per bird)")
    p.add_argument("--outdir", required=True)
    p.add_argument("--output-stem", required=True)
    p.add_argument("--no-title", action="store_true",
                   help="manuscript mode: drop title + subtitle + band labels")
    p.add_argument("--threshold", type=int, default=10,
                   help="min reads to call a group detected (default 10)")
    p.add_argument("--group-col", default="Group")
    p.add_argument("--cod-col", default="COD")
    args = p.parse_args()

    for pth in (args.counts, args.metadata):
        if not Path(pth).exists():
            log.error("path not found: %s", pth)
            return 1
    return build(args)


if __name__ == "__main__":
    raise SystemExit(main())
