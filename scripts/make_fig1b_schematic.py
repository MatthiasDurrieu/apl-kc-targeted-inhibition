#!/usr/bin/env python3
"""Generate Figure 1b schematic as an editable, version-controllable SVG.

Panel b of the manuscript figure: a simplified illustration of one simulated
training episode (stimulus A vs. compound AB) contrasting the *traditional*
model (left) with the *KC activity-modulation* model (right).

The SVG is emitted as clean, grouped XML so it can be tweaked afterwards in
Inkscape/Illustrator or by hand.  Convert to PDF for LaTeX with e.g.

    rsvg-convert -f pdf -o figures/pdf/fig1b_schematic.pdf figures/svg/fig1b_schematic.svg
    # or:  inkscape figures/svg/fig1b_schematic.svg --export-filename=figures/pdf/fig1b_schematic.pdf
    # or:  cairosvg figures/svg/fig1b_schematic.svg -o figures/pdf/fig1b_schematic.pdf

Run:  python scripts/make_fig1b_schematic.py
"""
from __future__ import annotations

from pathlib import Path

# ── Palette ──────────────────────────────────────────────────────────────────
INK        = "#1a1a1a"   # default stroke / text
KC_ON      = "#1a1a1a"   # active KC cell (traditional, binary)
KC_OFF     = "#ffffff"   # inactive KC cell
RED        = "#d1322e"   # CS+ / reinforced / potentiated
GREEN      = "#2f9e44"   # CS- / non-reinforced avoidance
GREY_EDGE  = "#555555"
DOPA       = "#8a4fb3"   # dopaminergic pathway
FONT       = "font-family='Helvetica, Arial, sans-serif'"

# graded greys used for the KC-modulation panel (0 = off .. 4 = full)
GRADED = ["#ffffff", "#c9c9c9", "#9a9a9a", "#5f5f5f", "#1a1a1a"]

# ── Small SVG helpers ────────────────────────────────────────────────────────

def rect(x, y, w, h, fill="none", stroke=INK, sw=1.4, rx=0, extra=""):
    r = f' rx="{rx}"' if rx else ""
    return (f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" '
            f'fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{r} {extra}/>')


def line(x1, y1, x2, y2, stroke=INK, sw=1.4, dash="", extra=""):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'stroke="{stroke}" stroke-width="{sw}"{d} {extra}/>')


def text(x, y, s, size=13, fill=INK, anchor="start", weight="normal",
         style="normal", extra=""):
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" '
            f'text-anchor="{anchor}" font-weight="{weight}" '
            f'font-style="{style}" {FONT} {extra}>{s}</text>')


def arrow(x1, y1, x2, y2, stroke=INK, sw=1.6):
    return line(x1, y1, x2, y2, stroke=stroke, sw=sw,
                extra=f'marker-end="url(#arrow)"')


# ── KC layer + activation rows ───────────────────────────────────────────────

N_KC = 12          # KCs drawn (illustrative subset of the 2000 in the model)
CELL_W = 20
CELL_H = 24


def kc_row(x0, y, pattern, fills):
    """A row of N_KC cells. pattern[i] indexes into fills[]."""
    parts = [f'<g>']
    for i, p in enumerate(pattern):
        parts.append(rect(x0 + i * CELL_W, y, CELL_W, CELL_H,
                          fill=fills[p], stroke=GREY_EDGE, sw=1.0))
    parts.append('</g>')
    return "\n".join(parts)


def kc_activity_lines(x0, y_top, y_bot, active, colors):
    """Vertical 'spikes' above the rows; active[i] scales height, colors[i] hue."""
    parts = ['<g>']
    for i in range(N_KC):
        cx = x0 + i * CELL_W + CELL_W / 2
        h = active[i]
        if h <= 0:
            continue
        yt = y_bot - h * (y_bot - y_top)
        parts.append(line(cx, y_bot, cx, yt, stroke=colors[i], sw=2.6))
    parts.append('</g>')
    return "\n".join(parts)


# ── Avoidance bar chart (bottom of each subpanel) ────────────────────────────

def avoidance_block(ox, oy, cs_plus, cs_minus, delta_marks, title):
    """Relative-avoidance mini chart.

    cs_plus / cs_minus : list of 3 bar heights (Trial 1, 3, 5), range 0..1
    delta_marks        : list of 3 delta heights drawn as open rect atop CS- bar
    """
    W_BAR = 26
    GAP = 14
    ROW_H = 62
    BASE_LEN = 96          # full-scale bar length
    x_axis = ox + 78       # bars grow rightwards from here
    parts = ['<g>']
    parts.append(text(ox, oy - 12, title, size=12, style="italic"))

    # compact CS+/CS- legend
    parts.append(rect(x_axis, oy - 4, 12, 12, fill=RED, stroke=INK, sw=0.8))
    parts.append(text(x_axis + 16, oy + 6, "CS+", size=11, fill=RED, weight="bold"))
    parts.append(rect(x_axis + 60, oy - 4, 12, 12, fill=GREEN, stroke=INK, sw=0.8))
    parts.append(text(x_axis + 76, oy + 6, "CS−", size=11, fill=GREEN,
                      weight="bold"))

    labels = ["Trial 1", "Trial 3", "Trial 5"]
    for r in range(3):
        ry = oy + 26 + r * ROW_H
        parts.append(text(ox, ry + W_BAR + GAP / 2 + 4, labels[r], size=11,
                          anchor="start"))
        # baseline
        parts.append(line(x_axis, ry - 4, x_axis, ry + 2 * W_BAR + GAP + 4,
                          stroke=INK, sw=1.2))
        # CS+ bar (red, upper)
        lp = cs_plus[r] * BASE_LEN
        parts.append(rect(x_axis, ry, lp, W_BAR, fill=RED, stroke=INK, sw=1.0))
        # CS- bar (green, lower)
        lm = cs_minus[r] * BASE_LEN
        yb = ry + W_BAR + GAP
        parts.append(rect(x_axis, yb, lm, W_BAR, fill=GREEN, stroke=INK, sw=1.0))
        # delta marker (open rectangle showing the reduction vs. full avoidance)
        dm = delta_marks[r] * BASE_LEN
        if dm > 0.5:
            parts.append(rect(x_axis + lm, yb, dm, W_BAR, fill="none",
                              stroke=INK, sw=1.0, extra="stroke-dasharray='3,2'"))
            if r == 0:
                parts.append(text(x_axis + lm + dm + 6, yb + W_BAR / 2 + 4,
                                  "ΔMBON", size=10, style="italic"))
    return "\n".join(parts) + "\n</g>"


# ── One circuit sub-panel ────────────────────────────────────────────────────

def subpanel(ox, oy, title, *, modulated):
    """Draw a circuit sub-panel with its top-left origin at (ox, oy)."""
    parts = [f'<g>']
    parts.append(text(ox + 235, oy + 4, title, size=15, anchor="middle",
                      weight="bold"))

    label_x = ox + 30          # A / AB labels
    grid_x  = ox + 70          # first cell x
    row_a_y = oy + 78
    row_ab_y = oy + 150
    top_y = oy + 22            # KC spike tops
    spike_bot = oy + 58

    # ---- KC activity spikes (top) --------------------------------------------
    if modulated:
        # A: some KCs potentiated (red, taller); AB: mixed
        heights = [0, .9, 0, .5, 0, .7, 0, 0, .6, 0, .4, 0]
        cols = [RED if h > .6 else INK for h in heights]
    else:
        heights = [0, .7, 0, .7, 0, .7, 0, 0, .7, 0, .7, 0]
        cols = [INK] * N_KC
    parts.append(kc_activity_lines(grid_x, top_y, spike_bot, heights, cols))

    # ---- Row A ----------------------------------------------------------------
    parts.append(text(label_x, row_a_y + CELL_H / 2 + 5, "A", size=14,
                      anchor="middle", weight="bold"))
    if modulated:
        pat_a = [0, 3, 0, 2, 0, 4, 0, 0, 3, 0, 2, 0]
        parts.append(kc_row(grid_x, row_a_y, pat_a, GRADED))
    else:
        pat_a = [0, 4, 0, 4, 0, 4, 0, 0, 4, 0, 4, 0]
        parts.append(kc_row(grid_x, row_a_y, pat_a, GRADED))

    # ---- Row AB ---------------------------------------------------------------
    parts.append(text(label_x, row_ab_y + CELL_H / 2 + 5, "AB", size=14,
                      anchor="middle", weight="bold"))
    if modulated:
        pat_ab = [3, 3, 0, 2, 4, 4, 0, 2, 3, 0, 2, 3]
        parts.append(kc_row(grid_x, row_ab_y, pat_ab, GRADED))
    else:
        pat_ab = [4, 4, 0, 4, 4, 4, 0, 4, 4, 0, 4, 4]
        parts.append(kc_row(grid_x, row_ab_y, pat_ab, GRADED))

    grid_right = grid_x + N_KC * CELL_W

    # ---- PN inputs (diagonal lines feeding the rows) --------------------------
    for (ry, tag) in [(row_a_y, "PN"), (row_ab_y, "PN")]:
        pnx = ox + 8
        pny = ry + CELL_H + 16
        for tx in (grid_x + 20, grid_x + 70, grid_x + 130):
            parts.append(line(pnx, pny, tx, ry + CELL_H, stroke=INK, sw=0.9))
        parts.append(text(pnx - 4, pny + 12, tag, size=11, anchor="start"))

    # ---- APL (right vertical) -------------------------------------------------
    apl_x = grid_right + 26
    parts.append(line(apl_x, row_a_y - 6, apl_x, row_ab_y + CELL_H + 6,
                      stroke=GREEN if modulated else INK, sw=2.6))
    parts.append(text(apl_x + 8, (row_a_y + row_ab_y) / 2 + 4, "APL", size=13,
                      weight="bold",
                      fill=GREEN if modulated else INK))
    # APL feedback arrows onto rows
    for ry in (row_a_y + CELL_H / 2, row_ab_y + CELL_H / 2):
        parts.append(line(apl_x, ry, grid_right + 2, ry,
                          stroke=GREEN if modulated else INK, sw=1.2,
                          extra="marker-end='url(#tee)'"))

    # ---- MBON readout (arrow down) --------------------------------------------
    mbon_y = row_ab_y + CELL_H + 54
    parts.append(arrow(grid_x + N_KC * CELL_W / 2, row_ab_y + CELL_H + 8,
                       grid_x + N_KC * CELL_W / 2, mbon_y - 6))
    parts.append(text(grid_x + N_KC * CELL_W / 2 + 8, mbon_y + 4, "MBON",
                      size=13, weight="bold"))

    # ---- Modulation-specific: CS+US / dopaminergic / D2R ----------------------
    if modulated:
        cs_x = apl_x + 70
        parts.append(text(cs_x, oy + 20, "CS+US", size=12, anchor="middle",
                          weight="bold", fill=RED))
        parts.append(arrow(cs_x, oy + 26, cs_x, oy + 52, stroke=DOPA, sw=1.6))
        parts.append(text(cs_x, oy + 68, "Dopaminergic", size=10,
                          anchor="middle", fill=DOPA))
        parts.append(text(cs_x, oy + 80, "neurons", size=10, anchor="middle",
                          fill=DOPA))
        parts.append(arrow(cs_x - 6, oy + 88, apl_x + 4,
                           (row_a_y + row_ab_y) / 2 - 6, stroke=DOPA, sw=1.4))
        parts.append(text(apl_x + 34, (row_a_y + row_ab_y) / 2 + 20, "D2R",
                          size=10, fill=DOPA, anchor="middle"))

    # ---- KC-activities annotation (left panel only) ---------------------------
    if not modulated:
        parts.append(text(grid_right + 2, top_y - 4, "KC activities", size=11,
                          anchor="start"))

    parts.append("</g>")
    return "\n".join(parts)


# ── Assemble ─────────────────────────────────────────────────────────────────

def build_svg() -> str:
    W, H = 1120, 640
    defs = f'''<defs>
  <marker id="arrow" markerWidth="9" markerHeight="9" refX="7" refY="3"
          orient="auto" markerUnits="strokeWidth">
    <path d="M0,0 L7,3 L0,6 Z" fill="{INK}"/>
  </marker>
  <marker id="tee" markerWidth="6" markerHeight="10" refX="1" refY="5"
          orient="auto" markerUnits="strokeWidth">
    <path d="M1,0 L1,10" stroke="{GREEN}" stroke-width="2"/>
  </marker>
</defs>'''

    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
           f'viewBox="0 0 {W} {H}">']
    out.append(defs)
    out.append(rect(0, 0, W, H, fill="#ffffff", stroke="none"))

    # ---- legend column (far left) --------------------------------------------
    lg_x, lg_y = 14, 120
    legend = [
        ("PN", "Projection Neurons"),
        ("KC", "Kenyon Cell"),
        ("MBON", "Mushroom Body Output Neuron"),
        ("APL", "Anterior Paired Lateral neuron"),
    ]
    for i, (k, v) in enumerate(legend):
        y = lg_y + i * 46
        out.append(text(lg_x, y, f"{k}:", size=11, weight="bold"))
        out.append(text(lg_x, y + 14, v, size=10))

    # ---- two circuit sub-panels ----------------------------------------------
    out.append(subpanel(180, 30, "Traditional model", modulated=False))
    out.append(subpanel(620, 30, "Model with KC's activity modulation",
                        modulated=True))

    # ---- avoidance charts -----------------------------------------------------
    # Traditional: CS- avoidance stays high across trials (NP unsolved)
    out.append(avoidance_block(
        215, 360,
        cs_plus=[0.85, 0.88, 0.90],
        cs_minus=[0.78, 0.80, 0.80],
        delta_marks=[0.06, 0.06, 0.06],
        title="relative avoidance"))
    # KC modulation: CS- avoidance shrinks across trials (NP solved)
    out.append(avoidance_block(
        655, 360,
        cs_plus=[0.85, 0.90, 0.94],
        cs_minus=[0.72, 0.45, 0.20],
        delta_marks=[0.10, 0.30, 0.50],
        title="relative avoidance"))

    out.append('</svg>')
    return "\n".join(out)


def main():
    repo = Path(__file__).resolve().parents[1]
    svg = build_svg()
    for d, name in [(repo / "figures" / "svg", "fig1b_schematic.svg")]:
        d.mkdir(parents=True, exist_ok=True)
        (d / name).write_text(svg, encoding="utf-8")
        print("wrote", d / name)


if __name__ == "__main__":
    main()
