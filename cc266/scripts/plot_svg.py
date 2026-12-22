"""Draw results/relative_frequency.tsv as a static SVG (no dependencies).

Three stacked panels with one shared scale. Each shows the count of every
change size divided by the smooth background (the quadratic part of the fit
that also contains the 11.2 bp cosine; column `<type>_rel`):
  1. divergent spacers, page_filters reading (all matched spacers)
  2. divergent spacers, bound_ok reading (both gene starts line up)
  3. convergent spacers, bound_ok reading (both gene ends line up; the control)
Vertical lines mark whole turns of 11.2 bp. Open circles mark sizes that are
multiples of 3 bp.

Usage:
    python -I plot_svg.py results/relative_frequency.tsv results/relative_frequency.svg
"""
import csv
import math
import sys

PANELS = (("page_filters", "divergent", "Divergent", "all matched spacers"),
          ("bound_ok", "divergent", "Divergent", "only where both gene starts line up in the two species"),
          ("bound_ok", "convergent", "Convergent (control)", "only where both gene ends line up"))
PERIOD = 11.2
W, PANEL_H, LEFT, RIGHT, TOP, GAP, BOTTOM = 760, 150, 52, 20, 76, 40, 46
INK, MUTED, GRID, SURFACE, SERIES = "#191919", "#666666", "#e6e6e6", "#ffffff", "#257de0"
FONT = "font-family=\"-apple-system,'Segoe UI',Helvetica,Arial,sans-serif\""


def main():
    src, dst = sys.argv[1], sys.argv[2]
    with open(src, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    sizes = sorted({int(r["size_bp"]) for r in rows})
    rel, total = {}, {}
    for reading, t, _, _ in PANELS:
        mine = sorted((r for r in rows if r["reading"] == reading), key=lambda r: int(r["size_bp"]))
        rel[(reading, t)] = [float(r[t + "_rel"]) for r in mine]
        total[(reading, t)] = sum(int(r[t]) for r in mine)
    lo = math.floor(min(min(v) for v in rel.values()) * 10) / 10
    hi = math.ceil(max(max(v) for v in rel.values()) * 10) / 10
    plot_w = W - LEFT - RIGHT
    height = TOP + 3 * PANEL_H + 2 * GAP + BOTTOM

    def x(d):
        return LEFT + (d - sizes[0]) / (sizes[-1] - sizes[0]) * plot_w

    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {height}" width="{W}" '
           f'height="{height}" role="img" aria-label="Frequency of each length change relative '
           f'to a smooth background, for divergent, tandem and convergent spacers">',
           f'<rect width="{W}" height="{height}" fill="{SURFACE}"/>',
           f'<text x="{LEFT}" y="22" {FONT} font-size="14" font-weight="600" fill="{INK}">'
           f'Length changes between sister species, relative to a smooth background</text>',
           f'<text x="{LEFT}" y="40" {FONT} font-size="12" fill="{MUTED}">'
           f'1.0 = as frequent as the background. Vertical lines: whole turns of {PERIOD} bp. '
           f'Circles: multiples of 3 bp.</text>']
    turns = [k * PERIOD for k in range(1, 7) if sizes[0] <= k * PERIOD <= sizes[-1]]
    for pi, (reading, t, title, note) in enumerate(PANELS):
        key = (reading, t)
        top = TOP + pi * (PANEL_H + GAP)

        def y(v, top=top):
            return top + (hi - v) / (hi - lo) * PANEL_H

        ticks = [round(lo + 0.1 * k, 1) for k in range(int(round((hi - lo) * 10)) + 1)]
        for v in ticks:
            if round(v * 10) % 2 == 0 or v == 1.0:
                out.append(f'<line x1="{LEFT}" x2="{W - RIGHT}" y1="{y(v):.1f}" y2="{y(v):.1f}" '
                           f'stroke="{MUTED if v == 1.0 else GRID}" stroke-width="1"/>')
                out.append(f'<text x="{LEFT - 8}" y="{y(v) + 4:.1f}" {FONT} font-size="11" '
                           f'text-anchor="end" fill="{MUTED}">{v:.1f}</text>')
        for k, turn in enumerate(turns, 1):
            out.append(f'<line x1="{x(turn):.1f}" x2="{x(turn):.1f}" y1="{top}" y2="{top + PANEL_H}" '
                       f'stroke="{GRID}" stroke-width="1"/>')
            if pi == 0:
                label = f"{k} turn" if k == 1 else f"{k} turns"
                out.append(f'<text x="{x(turn) + 4:.1f}" y="{top + 11}" {FONT} font-size="11" '
                           f'fill="{MUTED}">{label}</text>')
        points = " ".join(f"{x(d):.1f},{y(v):.1f}" for d, v in zip(sizes, rel[key]))
        out.append(f'<polyline points="{points}" fill="none" stroke="{SERIES}" stroke-width="2" '
                   f'stroke-linejoin="round" stroke-linecap="round"/>')
        for d, v in zip(sizes, rel[key]):
            if d % 3 == 0:
                out.append(f'<circle cx="{x(d):.1f}" cy="{y(v):.1f}" r="3" fill="{SURFACE}" '
                           f'stroke="{SERIES}" stroke-width="1.5"/>')
        out.append(f'<text x="{LEFT}" y="{top - 9}" {FONT} font-size="12" '
                   f'fill="{INK}"><tspan font-weight="600">{title}</tspan>'
                   f' - {note}, {total[key]:,} changes</text>')
    base = TOP + 3 * PANEL_H + 2 * GAP
    for d in range(10, sizes[-1] + 1, 10):
        out.append(f'<text x="{x(d):.1f}" y="{base + 16}" {FONT} font-size="11" text-anchor="middle" '
                   f'fill="{MUTED}">{d}</text>')
    out.append(f'<text x="{LEFT + plot_w / 2:.1f}" y="{base + 36}" {FONT} font-size="12" '
               f'text-anchor="middle" fill="{MUTED}">Net length change of the spacer (bp)</text>')
    out.append("</svg>")
    with open(dst, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
