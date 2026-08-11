"""Shared styling helpers for all publication figures."""

import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

# ── Genotype constants ─────────────────────────────────────────────────────────

GENOTYPE_ORDER = ['ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924']
BOX_FILLS_3 = {'ShiXIIIxCS': '#bfbfbf', 'ShiXIIIxVT43924': 'white', 'CSxVT43924': '#595959'}

# Raw genotype codes -> the notation used in the manuscript text/captions
# (e.g. "UAS-Shi\textsuperscript{ts}/CS"). Figures use plain-text approximations
# since matplotlib mathtext superscripts hit font-lookup issues in this
# environment; "ts"/"RNAi" read unambiguously without true superscript styling.
GENOTYPE_LABELS = {
    'ShiXIIIxCS':      'UAS-Shi-ts/CS',
    'ShiXIIIxVT43924': 'UAS-Shi-ts/VT43924-Gal4',
    'CSxVT43924':      'VT43924-Gal4/CS',
    'VT43924xCS':      'VT43924-Gal4/CS',
    'CSxGAD_RNAi':          'UAS-GAD-RNAi/CS',
    'VT43924xGAD_RNAi':     'UAS-GAD-RNAi/VT43924-Gal4',
    'VT43924xTBH_RNAi':     'UAS-TBh-RNAi/VT43924-Gal4',
    'CSxTBH_RNAi':          'UAS-TBh-RNAi/CS',
    '26001xCS':        '26001-RNAi/CS',
    '26001xVT43924':   '26001-RNAi/VT43924-Gal4',
    '50621xVT43924':   '50621-RNAi/VT43924-Gal4',
    '50621xCS':        '50621-RNAi/CS',
}

# ── OdTest point style ─────────────────────────────────────────────────────────

ODTEST_MARKERS = {
    'OvB':    'D',
    'OvOB':   'o',
    'BvOB':   '^',
    "OvsO'":  's',
}
ODTEST_COLORS = {
    'OvB':    'black',
    'OvOB':   'black',
    'BvOB':   'red',
    "OvsO'":  'black',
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


# ── Significance brackets ──────────────────────────────────────────────────────

def draw_bracket(ax, x_order, x1, x2, y, label, tip_len=0.04, lw=1.2, tips=True):
    """
    Draw a manual significance bracket between two categorical x positions.

    x_order: list of displayed category labels in left-to-right order.
    x1, x2: label strings (must be in x_order).
    y: y-position of the top of the bracket in data coordinates.
    label: annotation string, e.g. '*', '**', 'n.s'.
    tips: if True, draw downward end ticks pointing at the two boxes (pairwise
          comparison). Set False for a group-level bracket spanning >2 boxes,
          which should be a flat line with no ticks.
    """
    i1 = x_order.index(x1)
    i2 = x_order.index(x2)
    x_lo, x_hi = min(i1, i2), max(i1, i2)
    ys = [y - tip_len, y, y, y - tip_len] if tips else [y, y, y, y]
    ax.plot(
        [x_lo, x_lo, x_hi, x_hi], ys,
        lw=lw, c='black', clip_on=False,
    )
    fontsize = 10 if label == 'n.s' else 14
    ax.text(
        (x_lo + x_hi) / 2, y + tip_len * 0.4, label,
        ha='center', va='bottom', fontsize=fontsize,
    )


# ── Core jitter-boxplot ────────────────────────────────────────────────────────

def jitter_boxplot(
    ax, data, x, y, order,
    hue=None, hue_palette=None, hue_markers=None,
    box_palette=None,
    jitter=0.12, point_size=4,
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
    palette = box_palette or {k: BOX_FILLS_3.get(k, 'white') for k in order}

    sns.boxplot(
        ax=ax, data=data, x=x, y=y, order=order,
        hue=x, hue_order=order, palette=palette, legend=False,
        width=0.6, fliersize=0, linewidth=1.2,
        boxprops=dict(edgecolor='black'),
        medianprops=dict(color='black', lw=1.5),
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
                linewidth=0.4, alpha=0.85,
            )

    if x == 'Genotype':
        ax.set_xticklabels([GENOTYPE_LABELS.get(t.get_text(), t.get_text())
                            for t in ax.get_xticklabels()])

    ax.axhline(hline, color='red', linestyle=':', linewidth=2)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if ylim:
        ax.set_ylim(*ylim)
    apply_theme(ax)
    return ax
