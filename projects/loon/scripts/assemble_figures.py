#!/usr/bin/env python3
"""
assemble_figures.py  —  Common Loon manuscript figure composer

Builds the NUMBERED submission deliverables (Figure1..Figure6, FigureS1..S4) from the
finalized component panels in figures_manuscript_v2/. Single source of truth for
"which panel is which manuscript figure" (the SUBMISSION manifest below).

- Multi-panel figures: composed from SVG, panel letters (a/b/c/d) added HERE (one place).
- Single-panel figures: the finalized panel is copied + renamed to its Figure number.
- Output: results/figures_submission/  ONLY. Vector master (.svg) + TIFF @600dpi for BMC.
  Nothing is written by hand; re-run this to regenerate the submission set.

Deps: svgutils, cairosvg (for TIFF). Install: pip install svgutils cairosvg --break-system-packages
Run:  python scripts/assemble_figures.py            # all
      python scripts/assemble_figures.py Figure3    # one
"""
from __future__ import annotations
import os, sys, shutil
import svgutils.transform as sg

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MS   = os.path.join(ROOT, "results", "figures_manuscript_v2")
ENT  = os.path.join(ROOT, "results", "16S", "figures")          # enterococcus lives here
OUT  = os.path.join(ROOT, "results", "figures_submission")

# ── SUBMISSION MANIFEST: component panel -> manuscript figure ───────────────────────────
# 'single': one finalized panel, copied+renamed.  'panels': [(letter, path), ...] composed.
# 'cols': panels per row for multi-panel layout.
def P(*parts): return os.path.join(MS, *parts)
SUBMISSION = {
    "Figure2": {"single": P("16S", "season", "16S_season_bray_curtis_pcoa.svg")},
    "Figure3": {"cols": 2, "panels": [
        ("a", P("16S", "DvT", "16S_DvT_jaccard_pcoa.svg")),
        ("b", P("16S", "DvT", "16S_DvT_bray_curtis_pcoa.svg")),
        ("c", P("16S", "DvT", "16S_DvT_ancombc_wong.svg")),
        ("d", P("16S", "COD", "16S_COD_robustness_ancombc.svg")),
    ]},
    "Figure1": {"single": P("16S", "all", "16S_unrarefied_all_barplot_wong.svg")},
    "Figure5": {"single": os.path.join(ROOT, "results", "multimarker", "pooled", "habitat_composition_by_season_stacked.svg")},
    "Figure4": {"single": P("18S", "all", "18S_parasite_detection_vs_necropsy.svg")},
    "FigureS5": {"single": P("multimarker", "dietary_detection_heatmap_perbird.svg")},
    "Figure6": {"single": os.path.join(ROOT, "results", "adenovirus", "adeno_phylo_tree_otu1only.svg")},
    "FigureS1": {"single": P("16S", "season", "16S_season_pcoa_4metric.svg")},
    "FigureS2": {"single": P("16S", "DvT", "16S_DvT_pcoa_4metric.svg")},
    "FigureS4": {"single": P("16S", "DvT", "16S_DvT_alpha_rarefaction.svg")},
    # Figure5 (diet heatmap), Figure6 (adeno tree), S1/S2 (metric grids), S3 (gel) added
    # as their finalized panels land — same pattern.
}

LETTER_SIZE = 20   # pt
LETTER_FONT = "Arial"


def _dims(svgfile):
    """Return (w, h) in px from an svgutils SVGFigure, coping with unit suffixes."""
    def num(v):
        if v is None: return None
        return float(str(v).replace("px", "").replace("pt", "").strip())
    w, h = num(svgfile.width), num(svgfile.height)
    return w, h


def compose(name, spec):
    os.makedirs(OUT, exist_ok=True)

    # single-panel: copy + rename, no composition
    if "single" in spec:
        src = spec["single"]
        if not os.path.exists(src):
            print(f"  [MISS] {name}: {src}"); return False
        dst = os.path.join(OUT, f"{name}.svg")
        shutil.copyfile(src, dst)
        print(f"  {name}  <- (single) {os.path.relpath(src, ROOT)}")
        _rasterize(dst, name)
        return True

    # multi-panel: grid layout
    panels = spec["panels"]
    cols = spec.get("cols", 2)
    missing = [p for _, p in panels if not os.path.exists(p)]
    if missing:
        for m in missing: print(f"  [MISS] {name}: {m}")
        return False

    figs = [(ltr, sg.fromfile(p)) for ltr, p in panels]
    dims = [_dims(f) for _, f in figs]
    # fall back to a default cell if a panel lacks explicit width/height
    cellw = max((d[0] for d in dims if d[0]), default=400)
    cellh = max((d[1] for d in dims if d[1]), default=350)
    pad = 12

    roots = []
    for i, (ltr, f) in enumerate(figs):
        r = f.getroot()
        col, row = i % cols, i // cols
        x, y = col * (cellw + pad), row * (cellh + pad)
        r.moveto(x, y)
        roots.append(r)
        roots.append(sg.TextElement(x + 6, y + LETTER_SIZE, ltr,
                                    size=LETTER_SIZE, weight="bold", font=LETTER_FONT))

    nrows = (len(figs) + cols - 1) // cols
    W = cols * cellw + (cols - 1) * pad
    H = nrows * cellh + (nrows - 1) * pad
    out = sg.SVGFigure(f"{W}px", f"{H}px")
    out.append(roots)
    dst = os.path.join(OUT, f"{name}.svg")
    out.save(dst)
    # svgutils omits a viewBox, which breaks rasterizers ("SVG size undefined").
    # Inject an explicit viewBox matching the canvas so SVG->TIFF works.
    _add_viewbox(dst, W, H)
    print(f"  {name}  <- {len(panels)} panels ({cols}-col): "
          f"{', '.join(l for l, _ in panels)}")
    _rasterize(dst, name)
    return True


def _add_viewbox(svg_path, W, H):
    with open(svg_path) as fh:
        s = fh.read()
    if "viewBox" not in s:
        s = s.replace("<svg ", f'<svg viewBox="0 0 {W} {H}" ', 1)
    with open(svg_path, "w") as fh:
        fh.write(s)


def _rasterize(svg_path, name):
    """SVG -> TIFF @600 dpi for BMC. Skips (with a note) if cairosvg absent."""
    try:
        import cairosvg
    except ImportError:
        print(f"    (TIFF skipped for {name}: pip install cairosvg)")
        return
    tif = svg_path.replace(".svg", ".tiff")
    try:
        # Robustly compute output width from the viewBox at 600 dpi, since some
        # composed SVGs carry a unitless/mismatched width that makes dpi=600 a no-op.
        import re as _re
        _svg = open(svg_path).read()
        _vb = _re.search(r'viewBox="[\d.]+ [\d.]+ ([\d.]+) ([\d.]+)"', _svg)
        if _vb:
            _w_pt, _h_pt = float(_vb.group(1)), float(_vb.group(2))
            _out_w = int(round(_w_pt / 72.0 * 600))   # pt -> inches -> px @600dpi
            cairosvg.svg2png(url=svg_path, write_to=svg_path.replace(".svg", ".png"),
                             output_width=_out_w)
        else:
            cairosvg.svg2png(url=svg_path, write_to=svg_path.replace(".svg", ".png"), dpi=600)
        # cairosvg writes PNG; convert to TIFF via PIL if available
        try:
            from PIL import Image
            png = svg_path.replace(".svg", ".png")
            Image.open(png).save(tif, format="TIFF", dpi=(600, 600), compression="tiff_lzw")
            print(f"    tiff @600dpi -> {os.path.basename(tif)}")
        except ImportError:
            print(f"    (png @600dpi written; PIL absent for TIFF)")
    except Exception as e:
        print(f"    (raster failed for {name}: {e})")


def main():
    want = sys.argv[1:] or list(SUBMISSION.keys())
    print(f"Composing -> {os.path.relpath(OUT, ROOT)}/")
    ok = 0
    for name in want:
        if name not in SUBMISSION:
            print(f"  [SKIP] {name}: not in manifest"); continue
        if compose(name, SUBMISSION[name]):
            ok += 1
    print(f"\nDone: {ok}/{len(want)} figures composed.")


if __name__ == "__main__":
    main()
