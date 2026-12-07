"""Shared styling helpers for all publication figures."""

import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

# ── Genotype constants ─────────────────────────────────────────────────────────

GENOTYPE_ORDER = ['ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924']
BOX_FILLS_3 = {'ShiXIIIxCS': '#bfbfbf', 'ShiXIIIxVT43924': 'white', 'CSxVT43924': '#595959'}

# Raw genotype codes -> the notation used in the manuscript text/captions.
# Genotypes are written in italics (Drosophila convention): tick labels and
# legend entries built from these strings are drawn with fontstyle="italic",
# and the "ts" superscript is mathtext, whose letters are set in Arial italic
# (see the rcParams below).
GENOTYPE_LABELS = {
    'ShiXIIIxCS':      r'UAS-Shi$^{ts}$/CS',
    'ShiXIIIxVT43924': r'UAS-Shi$^{ts}$/VT43924-Gal4',
    'CSxVT43924':      'VT43924-Gal4/CS',
    'VT43924xCS':      'VT43924-Gal4/CS',
    'CSxGAD_RNAi':          'UAS-GAD-RNAi/CS',
    'VT43924xGAD_RNAi':     'UAS-GAD-RNAi/VT43924-Gal4',
    'VT43924xTBH_RNAi':     'UAS-Tβh-RNAi/VT43924-Gal4',
    'CSxTBH_RNAi':          'UAS-Tβh-RNAi/CS',
    '26001xCS':        '26001-RNAi/CS',
    '26001xVT43924':   '26001-RNAi/VT43924-Gal4',
    '50621xVT43924':   '50621-RNAi/VT43924-Gal4',
    '50621xCS':        '50621-RNAi/CS',
}

# Font: Arial everywhere; mathtext (used only for superscripts such as
# Shi^ts) in Arial too, italic letters by default.
plt.rcParams.update({
    "font.family": "Arial",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})

# Font sizes (pt) for the behavioural figures, which are drawn at their
# printed size (figsize = width in the manuscript), so these are the sizes
# the reader sees.
PRINT = dict(tick=7.5, geno=7.5, label=8, title=9, star=11, ns=8,
             legend=7.5, marker=5.0, box_lw=0.9, line_lw=0.9)

# ── OdTest point style ─────────────────────────────────────────────────────────

ODTEST_MARKERS = {
    'OvB':    'D',
    'OvOB':   'o',
    'BvOB':   '^',
    "OvsO'":  's',
}
# One colour per odour pair (Okabe-Ito, colour-blind safe), each point with a
# thin black edge so it stays visible on any box fill (greys, yellow/green
# GAD/TBh fills). Shapes are kept as a redundant code.
ODTEST_COLORS = {
    'OvB':    '#009E73',   # bluish green
    'OvOB':   '#0072B2',   # blue
    'BvOB':   '#D55E00',   # vermillion
    "OvsO'":  '#CC79A7',   # reddish purple
}

# ── Theme ──────────────────────────────────────────────────────────────────────

def apply_theme(ax, base_size=16):
    """Remove top/right spines, rotate x-labels — equivalent to theme_bw."""
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.tick_params(labelsize=base_size * 0.75)
    for tick in ax.get_xticklabels():
        tick.set_rotation(45)
        tick.set_ha('right')
        tick.set_fontweight('bold')
    for tick in ax.get_yticklabels():
        tick.set_fontweight('bold')
    ax.yaxis.label.set_size(base_size)
    ax.xaxis.label.set_size(base_size * 0.85)


def apply_print_theme(ax, geno_ticks=True, rotation=40):
    """Theme for the behavioural figures drawn at print size: no top/right
    spines, italic (genotype) x tick labels, PRINT font sizes."""
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.tick_params(labelsize=PRINT['tick'], width=PRINT['line_lw'], length=3)
    for side in ('left', 'bottom'):
        ax.spines[side].set_linewidth(PRINT['line_lw'])
    for tick in ax.get_xticklabels():
        tick.set_rotation(rotation)
        tick.set_ha('right')
        tick.set_rotation_mode('anchor')
        if geno_ticks:
            tick.set_fontstyle('italic')
            tick.set_fontsize(PRINT['geno'])
    ax.yaxis.label.set_size(PRINT['label'])
    ax.xaxis.label.set_size(PRINT['label'])


# ── Significance brackets ──────────────────────────────────────────────────────

def draw_bracket(ax, x_order, x1, x2, y, label, tip_len=0.04, lw=None, tips=True,
                 positions=None):
    """
    Draw a manual significance bracket between two categorical x positions.

    x_order: list of displayed category labels in left-to-right order.
    x1, x2: label strings (must be in x_order).
    y: y-position of the top of the bracket in data coordinates.
    label: annotation string, e.g. '*', '**', 'n.s'.
    tips: if True, draw downward end ticks pointing at the two boxes (pairwise
          comparison). Set False for a group-level bracket spanning >2 boxes,
          which should be a flat line with no ticks.
    positions: optional x coordinate of each category (default 0, 1, 2, ...),
          for axes where groups are spaced unevenly.
    """
    lw = PRINT['line_lw'] if lw is None else lw
    pos = list(range(len(x_order))) if positions is None else list(positions)
    i1 = pos[x_order.index(x1)]
    i2 = pos[x_order.index(x2)]
    x_lo, x_hi = min(i1, i2), max(i1, i2)
    ys = [y - tip_len, y, y, y - tip_len] if tips else [y, y, y, y]
    ax.plot(
        [x_lo, x_lo, x_hi, x_hi], ys,
        lw=lw, c='black', clip_on=False,
    )
    fontsize = PRINT['ns'] if label.startswith('n.s') else PRINT['star']
    ax.text(
        (x_lo + x_hi) / 2, y + (tip_len * 0.4 if label.startswith('n.s') else -tip_len * 0.3),
        label,
        ha='center', va='bottom', fontsize=fontsize,
    )


# ── Core jitter-boxplot ────────────────────────────────────────────────────────

def jitter_boxplot(
    ax, data, x, y, order,
    hue=None, hue_palette=None, hue_markers=None,
    box_palette=None,
    jitter=0.12, point_size=None,
    ylim=None,
    ylabel='Performance Index (PI)',
    xlabel='Genotype',
    hline=0.0,
):
    """
    Boxplot + per-OdTest jittered points + reference hline.

    When hue is provided, loops over hue categories so each can have its
    own marker shape (seaborn stripplot doesn't natively support per-point
    markers, so we call stripplot once per hue level).
    """
    point_size = PRINT['marker'] if point_size is None else point_size
    palette = box_palette or {k: BOX_FILLS_3.get(k, 'white') for k in order}

    sns.boxplot(
        ax=ax, data=data, x=x, y=y, order=order,
        hue=x, hue_order=order, palette=palette, legend=False,
        width=0.6, fliersize=0, linewidth=PRINT['box_lw'],
        boxprops=dict(edgecolor='black'),
        medianprops=dict(color='black', lw=PRINT['box_lw'] * 1.4),
        whiskerprops=dict(color='black'),
        capprops=dict(color='black'),
    )

    if hue is not None and hue_palette is not None:
        present = [v for v in (hue_markers or hue_palette).keys()
                   if v in data[hue].values]
        for hv in present:
            sub = data[data[hue] == hv]
            # seaborn's stripplot jitter draws from the numpy global RNG with
            # no seed hook of its own; fix it here so dot positions (cosmetic,
            # not data) are reproducible across regenerations.
            np.random.seed(0)
            sns.stripplot(
                ax=ax, data=sub, x=x, y=y, order=order,
                color=hue_palette.get(hv, 'black'),
                marker=(hue_markers or {}).get(hv, 'o'),
                jitter=jitter, size=point_size,
                edgecolor='black', linewidth=0.4, alpha=0.9,
            )

    if x == 'Genotype':
        ax.set_xticklabels([GENOTYPE_LABELS.get(t.get_text(), t.get_text())
                            for t in ax.get_xticklabels()])

    ax.axhline(hline, color='red', linestyle=':', linewidth=1.2, zorder=0.5)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if ylim:
        ax.set_ylim(*ylim)
    apply_print_theme(ax)
    return ax


# ── Box + beeswarm style (manuscript Figs 2 and 3, Dec 2026) ───────────────────
# Ported from scripts/style_variants_261207.py (variants V1/V2). Boxes with
# thick dark outlines, points in a non-overlapping beeswarm centred on the box,
# odour pair coded by marker shape (and by colour if pt_color says so), and
# genotypes given by a +/- transgene table under the axis.

SWARM_DARK = "#1a1a1a"
SWARM_BOX_LW, SWARM_MED_LW = 0.8, 1.5
SWARM_ODS = ["OvB", "OvOB", "BvOB"]
SWARM_OVERLAP = {"count": 0}   # points that could not avoid overlap (diagnostic)


def swarm_offsets(ax, ys, x0, ms_pt, half, overlap=0.0):
    """Greedy beeswarm: x offsets (data units) so that no two markers of
    diameter ms_pt overlap; |offset| <= half (if impossible, the least-
    overlapping position is used and counted in SWARM_OVERLAP).
    overlap: allowed fractional overlap between neighbours (0 = none)."""
    fig = ax.figure
    x_lo, x_hi = ax.get_xlim(); y_lo, y_hi = ax.get_ylim()
    w_in = ax.get_position().width * fig.get_figwidth()
    h_in = ax.get_position().height * fig.get_figheight()
    d_in = ms_pt / 72.0
    d_min = d_in * (1.0 - overlap)
    sx = w_in / (x_hi - x_lo); sy = h_in / (y_hi - y_lo)   # inch per data unit
    order = np.argsort(ys)
    placed = []
    offs = np.zeros(len(ys))
    step = d_in / 3 / sx
    cands = [0.0]
    k = 1
    while k * step <= half + 1e-9:
        cands += [k * step, -k * step]; k += 1
    for i in order:
        yi = ys[i] * sy
        best, best_d, best_c = None, -1, 0.0
        for c in cands:
            xi = (x0 + c) * sx
            dmin = min((np.hypot(xi - px, yi - py) for px, py in placed), default=9)
            if dmin >= d_min:
                best = c; break
            if dmin > best_d:
                best_d, best_c = dmin, c
        if best is None:
            best = best_c; SWARM_OVERLAP["count"] += 1
        offs[i] = best
        placed.append(((x0 + best) * sx, yi))
    return offs


def box_width_pt(ax, box_w):
    """Printed width (pt) of a box of data width box_w on this axes
    (needs final axes position and xlim)."""
    x_lo, x_hi = ax.get_xlim()
    w_in = ax.get_position().width * ax.figure.get_figwidth()
    return box_w * w_in / (x_hi - x_lo) * 72.0


def swarm_boxplot(ax, df, order, ycol, odcol, ylim, box_fill, pt_color,
                  positions=None, box_w=0.55, half=0.33, ms=3.5,
                  mec="white", mew=0.3, alpha=0.85, x_pad=0.6,
                  overlap=0.0, ms_scale=None, box_lw=None):
    """Box (n >= 5) + beeswarm points for each genotype in `order`.

    box_fill(g) -> box face colour; pt_color(g, od) -> point face colour.
    Odour pair is always coded by ODTEST_MARKERS shape. The axes must already
    have its final position/size (the swarm is computed in inches).
    ms_scale=(ms0, box0_pt, k): if given, ms = ms0 * (box width / box0_pt)**k,
    so glyphs grow with the printed box width (overrides ms). k=1 keeps the
    glyph/box ratio but makes glyphs too big on wide boxes; k=0.5 is the
    compromise in use. The marker size used is stored as ax._swarm_ms."""
    pos = list(range(len(order))) if positions is None else list(positions)
    ax.set_xlim(pos[0] - x_pad, pos[-1] + x_pad); ax.set_ylim(*ylim)
    if ms_scale is not None:
        ms0, box0, k = ms_scale
        ms = ms0 * (box_width_pt(ax, box_w) / box0) ** k
    ax._swarm_ms = ms
    for x, g in zip(pos, order):
        sub = df[df["Genotype"] == g]
        y = sub[ycol].to_numpy()
        blw = SWARM_BOX_LW if box_lw is None else box_lw(g)
        if len(y) >= 5:
            ax.boxplot([y], positions=[x], widths=box_w, whis=1.5,
                       showfliers=False, patch_artist=True, zorder=2,
                       boxprops=dict(facecolor=box_fill(g), edgecolor=SWARM_DARK,
                                     lw=blw),
                       whiskerprops=dict(color=SWARM_DARK, lw=blw),
                       capprops=dict(color=SWARM_DARK, lw=blw),
                       medianprops=dict(color=SWARM_DARK, lw=SWARM_MED_LW,
                                        solid_capstyle="butt"))
        offs = swarm_offsets(ax, y, x, ms, half, overlap)
        ods = sub[odcol].to_numpy()
        for od in SWARM_ODS:
            m = ods == od
            if m.any():
                # zorder well above every box artist (medians sit at ~2.1)
                ax.plot(x + offs[m], y[m], ls="none", marker=ODTEST_MARKERS[od],
                        ms=ms * (0.85 if od == "OvB" else 1.0),
                        mfc=pt_color(g, od), mec=mec, mew=mew, alpha=alpha,
                        zorder=5, clip_on=False)
    ax.axhline(0, color="red", ls=":", lw=1.2, zorder=0.5)
    ax.set_xticks([])
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(PRINT["line_lw"])
    ax.tick_params(axis="y", labelsize=PRINT["tick"], width=PRINT["line_lw"], length=3)
    return pos


def genotype_table(ax, order, table, positions=None, names=True, fs=7.0, row_pt=9.0,
                   dy0=-4.0):
    """+/- transgene table under the x axis (replaces genotype tick labels).
    table = [(row label, {genotype: 1 if it carries the transgene}), ...];
    row labels are italic, drawn left of the y axis."""
    pos = list(range(len(order))) if positions is None else list(positions)
    for r, (name, has) in enumerate(table):
        dy = dy0 - row_pt * r
        for x, g in zip(pos, order):
            ax.annotate("+" if has.get(g, 0) else "\u2212", (x, 0),
                        xycoords=("data", "axes fraction"), xytext=(0, dy),
                        textcoords="offset points", ha="center", va="top",
                        fontsize=fs + 0.5, annotation_clip=False)
        if names:
            ax.annotate(name, (0, 0), xycoords="axes fraction",
                        xytext=(-4, dy - 0.5), textcoords="offset points",
                        ha="right", va="top", fontsize=fs, fontstyle="italic",
                        annotation_clip=False)
