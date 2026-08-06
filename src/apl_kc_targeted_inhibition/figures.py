"""All publication figure functions.

Each make_* function accepts the dict returned by load_all_data() and returns
a matplotlib Figure.  Call save_figure() to write SVG / PDF / PNG.

Main figures
------------
fig1a  — Traditional model: KC performance without KC activity modulation
fig1b  — KC-modulation model: performance with targeted KC inhibition
fig2   — Behavioural DC / NP (with odour-test legend)
fig3   — GAD / TBH RNAi knockdown (NF paradigm)
fig4a  — APL silencing on NF: 1 cycle vs 5 cycles
fig4b  — NP: CS+ / CS– selective APL blocking
fig5   — D2 receptor RNAi across training cycles

Supplementary figures
---------------------
supp1  — Traditional model across cycles (gradual-acquisition test)
supp2  — CS– avoidance reduction across training cycles
supp3  — Reversal learning (placeholder — simulation data pending)
supp4  — PF / PP: behavioural + simulated comparison
supp5  — APL engagement conditions: never / always / CS– specific
supp6  — Alternative hypotheses b / c / d (hypothesis-a data pending)
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.lines import Line2D

from apl_kc_targeted_inhibition.plot_utils import (
    BOX_FILLS_3,
    GENOTYPE_ORDER,
    ODTEST_COLORS,
    ODTEST_MARKERS,
    apply_theme,
    draw_bracket,
    jitter_boxplot,
)

# ── Data loading ───────────────────────────────────────────────────────────────

def _clean(df: pd.DataFrame) -> pd.DataFrame:
    df.columns = df.columns.str.strip()
    return df


def load_all_data(data_dir: Path) -> dict:
    """Load all data sources once and return as a named dict of DataFrames."""
    data_dir = Path(data_dir)
    xl = pd.ExcelFile(data_dir / "FigArt2.xlsx")
    return {
        # Behavioural data
        "fig1":              _clean(xl.parse("Fig1 (2)")),   # DC / NF / NP
        "fig2":              _clean(xl.parse("Fig2")),        # SS / PF / PP
        "fig3":              _clean(xl.parse("Fig3")),        # NF 1C vs 5C
        "fig5":              _clean(xl.parse("Fig5")),        # CS+/CS– selective NP
        "gadtbh":            _clean(xl.parse("GadTbh")),
        "d2":                _clean(xl.parse("D2")),
        "full_behaviour":    _clean(xl.parse("FullBehaviour")),
        # Model simulation data
        "fig1c_trad":        _clean(pd.read_excel(data_dir / "Data_fig1c_traditional.xlsx")),
        "fig1c_kc":          _clean(pd.read_excel(data_dir / "Data_fig1c_kc_modulation.xlsx")),
        "supp1_gradual":     _clean(pd.read_excel(data_dir / "Data_supp1_gradual.xlsx")),
        "model_kc":          _clean(pd.read_excel(data_dir / "Data_inhib_KC.xlsx")),
        "model_blocked":     _clean(pd.read_excel(data_dir / "Data_blocked_APL.xlsx")),
        "model_comp":        _clean(pd.read_excel(data_dir / "Comp_APL.xlsx")),
        "model_cs_sel":      _clean(pd.read_excel(data_dir / "CSplusCS-Block.xlsx")),
        "model_cs_blocl":    _clean(pd.read_excel(data_dir / "Data_CS_Blocl.xlsx")),
        "model_csplus_blocl": _clean(pd.read_excel(data_dir / "Data_CSplus_Blocl.xlsx")),
    }


# ── Output helpers ─────────────────────────────────────────────────────────────

def save_figure(fig: plt.Figure, name: str,
                out_dir: Path = Path("figures"), dpi: int = 300):
    """Save figure in SVG, PDF, and PNG formats under out_dir/{fmt}/name.{fmt}."""
    out_dir = Path(out_dir)
    for fmt in ("svg", "pdf", "png"):
        dest = out_dir / fmt
        dest.mkdir(parents=True, exist_ok=True)
        fig.savefig(dest / f"{name}.{fmt}", dpi=dpi, bbox_inches="tight")


# ── Internal helpers ───────────────────────────────────────────────────────────

def _odtest_col(df: pd.DataFrame) -> str:
    return "OdorsTest" if "OdorsTest" in df.columns else "OdTest"


_ODTEST_LABELS = {
    "OvB":   "O vs. B",
    "OvOB":  "O vs. OB",
    "BvOB":  "B vs. OB",
    "OvsO'": "O vs. O'",
}


def _odtest_legend(ax, df: pd.DataFrame, hue_col: str,
                   loc: str = "upper right", fontsize: int = 9,
                   bbox_to_anchor=None):
    """Attach an OdTest marker/colour legend to ax.

    Pass bbox_to_anchor (e.g. (1.01, 0.5)) to place the legend outside the axes.
    """
    present = set(df[hue_col].unique()) if hue_col in df.columns else set()
    elements = [
        Line2D([0], [0], marker=ODTEST_MARKERS[od], color=ODTEST_COLORS[od],
               linewidth=0, markersize=7, label=_ODTEST_LABELS.get(od, od))
        for od in ["OvB", "OvOB", "BvOB", "OvsO'"]
        if od in present
    ]
    if elements:
        ax.legend(handles=elements, title="Odors tested", loc=loc,
                  bbox_to_anchor=bbox_to_anchor,
                  fontsize=fontsize, title_fontsize=fontsize, framealpha=0.9)


def _faceted_jitter(df, para_col, para_order, brackets_by_para,
                    ncols, figsize, ylim, ylabel,
                    odtest_col=None, show_legend=False):
    """
    Multi-panel boxplot+jitter figure.

    brackets_by_para : dict  para_label → list[(x1, x2, y, label)]
    show_legend      : bool  attach OdTest legend to the last panel
    """
    nrows = int(np.ceil(len(para_order) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=figsize, sharey=True)
    axes = np.array(axes).flatten()

    last_hcol = None
    for i, (ax, para) in enumerate(zip(axes, para_order)):
        sub = df[df[para_col] == para]
        col = odtest_col or _odtest_col(sub)
        hcol = col if col in sub.columns else None
        last_hcol = hcol or last_hcol
        yl = ylabel if (i % ncols == 0) else ""
        jitter_boxplot(
            ax, sub, "Genotype", "IP", GENOTYPE_ORDER,
            hue=hcol,
            hue_palette=ODTEST_COLORS,
            hue_markers=ODTEST_MARKERS,
            ylim=ylim, ylabel=yl,
        )
        ax.set_title(para, fontsize=12, pad=6)
        for x1, x2, y, label in brackets_by_para.get(para, []):
            draw_bracket(ax, GENOTYPE_ORDER, x1, x2, y, label)

    if show_legend and last_hcol is not None:
        _odtest_legend(axes[len(para_order) - 1], df, last_hcol)

    for ax in axes[len(para_order):]:
        ax.set_visible(False)

    fig.tight_layout(w_pad=0.3)
    return fig


def _placeholder_fig(message: str) -> plt.Figure:
    """Return a simple figure displaying a 'data pending' notice."""
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.text(0.5, 0.5, message, ha="center", va="center",
            fontsize=13, wrap=True, transform=ax.transAxes,
            bbox=dict(boxstyle="round,pad=0.4", facecolor="#f5f5f5", edgecolor="#cccccc"))
    ax.set_axis_off()
    fig.tight_layout()
    return fig


# ── Model helpers ──────────────────────────────────────────────────────────────

def _viridis_palette(levels: list) -> dict:
    colors = plt.cm.viridis(np.linspace(0.1, 0.9, len(levels)))
    return {lv: tuple(c) for lv, c in zip(levels, colors)}


def _model_boxplot_by_cycle(df: pd.DataFrame, title: str,
                             y_col: str = "IP") -> plt.Figure:
    """Grouped boxplot: x=Protocol, hue=NbCycles coloured with viridis outlines."""
    proto_col = "Protocol"
    cycle_col = "NbCycles" if "NbCycles" in df.columns else "Cycle"
    df[cycle_col] = df[cycle_col].astype(str)
    proto_order = [p for p in ["DC", "NF", "NP", "PF", "PP"]
                   if p in df[proto_col].unique()]
    cycle_order = sorted(df[cycle_col].unique(),
                         key=lambda s: int("".join(filter(str.isdigit, s)) or "0"))
    palette = _viridis_palette(cycle_order)

    fig, ax = plt.subplots(figsize=(10, 6))
    sns.boxplot(
        ax=ax, data=df, x=proto_col, y=y_col, hue=cycle_col,
        order=proto_order, hue_order=cycle_order,
        palette=palette, fill=False, width=0.6, fliersize=0, linewidth=1.5,
    )
    ax.axhline(0, color="red", linestyle=":", linewidth=2)
    ax.set_title(title, fontsize=13)
    ax.set_ylabel("Learning Index (LI)" if y_col == "IP" else y_col)
    ax.set_xlabel("Protocol")
    ax.legend(title="Cycles", loc="upper right", fontsize=10)
    apply_theme(ax)
    fig.tight_layout()
    return fig


# ══════════════════════════════════════════════════════════════════════════════
# MAIN FIGURES
# ══════════════════════════════════════════════════════════════════════════════

def make_fig1a(data: dict) -> plt.Figure:
    """Fig 1a — Traditional model: KC performance without KC activity modulation."""
    return _model_boxplot_by_cycle(
        data["model_blocked"].copy(),
        "Traditional model — KC performance across training cycles",
    )


def make_fig1b(data: dict) -> plt.Figure:
    """Fig 1b — Model with KC activity modulation across training cycles."""
    return _model_boxplot_by_cycle(
        data["model_kc"].copy(),
        "KC activity modulation model",
    )


def _norm_cycle(df: pd.DataFrame) -> tuple[pd.DataFrame, str, list]:
    """Return (df, cycle_col, ordered cycle labels '1'..'5')."""
    cyc = "NbCycles" if "NbCycles" in df.columns else "Cycle"
    df[cyc] = (df[cyc].astype(str)
               .str.extract(r"(\d+)", expand=False))
    order = sorted(df[cyc].dropna().unique(), key=int)
    return df, cyc, order


def make_fig1c(data: dict, protocols=("DC", "NF", "NP")) -> plt.Figure:
    """Fig 1c — the two model panels side by side (manuscript layout).

    Left  : traditional model (KC modulation OFF)  = Data_fig1c_traditional
    Right : KC activity-modulation model           = Data_fig1c_kc_modulation
    Both share the same base parameters (default.toml); the traditional panel
    simply has the KC-modulation rates zeroed, so it is flat across cycles while
    the modulation panel improves with repetition (NP solved).  Restricted to
    the protocols shown in the paper (DC / NF / NP) with one shared cycles legend.
    """
    protocols = list(protocols)
    panels = [
        (data["fig1c_trad"].copy(), "Traditional model"),
        (data["fig1c_kc"].copy(),   "With KC's activity modulation"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), sharey=True)
    handles = labels = None

    for ax, (df, title) in zip(axes, panels):
        df = df[df["Protocol"].isin(protocols)].copy()
        df, cyc, cyc_order = _norm_cycle(df)
        palette = _viridis_palette(cyc_order)
        sns.boxplot(
            ax=ax, data=df, x="Protocol", y="IP", hue=cyc,
            order=protocols, hue_order=cyc_order,
            palette=palette, fill=False, width=0.62, fliersize=0,
            linewidth=1.4, gap=0.08,
        )
        ax.axhline(0, color="red", linestyle=":", linewidth=2)
        ax.set_title(title, fontsize=13)
        ax.set_xlabel("Protocol")
        ax.set_ylabel("Learning Index (LI)" if ax is axes[0] else "")
        if handles is None:
            handles, labels = ax.get_legend_handles_labels()
        if ax.get_legend() is not None:
            ax.get_legend().remove()
        apply_theme(ax)

    fig.legend(handles, labels, title="Training\ncycles", loc="center right",
               fontsize=10, title_fontsize=10, frameon=False)
    fig.tight_layout(rect=(0, 0, 0.9, 1.0))
    return fig


def make_fig2(data: dict) -> plt.Figure:
    """Fig 2 — Behavioural DC / NP with significance brackets and odour legend."""
    df = data["fig1"].copy()
    df = df[df["Para"].isin(["Differential Conditioning", "Negative Patterning"])]
    para_order = ["Differential Conditioning", "Negative Patterning"]
    brackets = {
        "Differential Conditioning": [
            ("ShiXIIIxCS", "CSxVT43924", 1.6, "n.s"),
        ],
        "Negative Patterning": [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 0.8, "*"),
            ("ShiXIIIxVT43924", "CSxVT43924", 0.9, "*"),
        ],
    }
    return _faceted_jitter(
        df, "Para", para_order, brackets,
        ncols=2, figsize=(10, 6),
        ylim=(-0.3, 2.0),
        ylabel="Relative Performance Index (PI)",
        show_legend=True,
    )


# ── Fig 3: GAD / TBH constants ─────────────────────────────────────────────────

_GADTBH_ORDER = [
    "CSxGAD_RNAi", "VT43924xGAD_RNAi", "VT43924xCS",
    "VT43924xTBH_RNAi", "CSxTBH_RNAi",
]
_GADTBH_FILLS = {
    "CSxGAD_RNAi":      "#ffec8b",
    "VT43924xGAD_RNAi": "#daa520",
    "VT43924xCS":       "#c0c0c0",
    "VT43924xTBH_RNAi": "#32cd32",
    "CSxTBH_RNAi":      "#98fb98",
}


def make_fig3(data: dict) -> plt.Figure:
    """Fig 3 — GAD / TBH RNAi knockdown (NF paradigm)."""
    df = data["gadtbh"].copy()
    odtest_col = _odtest_col(df)
    order = [g for g in _GADTBH_ORDER if g in df["Genotype"].unique()]

    fig, ax = plt.subplots(figsize=(11, 7.5))
    jitter_boxplot(
        ax, df, "Genotype", "IP", order,
        hue=odtest_col,
        hue_palette={"OvOB": "black", "BvOB": "red"},
        hue_markers={"OvOB": "o", "BvOB": "^"},
        box_palette={k: _GADTBH_FILLS.get(k, "#c0c0c0") for k in order},
        ylim=(-0.7, 1.7),
        ylabel="Relative Performance Index (PI)",
    )
    # Pairwise comparisons — bracket with end ticks pointing at the two boxes.
    for x1, x2, y, label in [
        ("CSxGAD_RNAi",      "VT43924xGAD_RNAi", 0.75, "**"),
        ("VT43924xGAD_RNAi", "VT43924xCS",        0.95, "**"),
        ("CSxGAD_RNAi",      "VT43924xCS",        1.15, "**"),
    ]:
        if x1 in order and x2 in order:
            draw_bracket(ax, order, x1, x2, y, label)
    # Group-level ANOVA (all three TBH groups) — flat bracket, no end ticks.
    if "VT43924xCS" in order and "CSxTBH_RNAi" in order:
        draw_bracket(ax, order, "VT43924xCS", "CSxTBH_RNAi", 1.45, "n.s",
                     tips=False)
    # Legend outside the axes (right) so it never overlaps the brackets.
    _odtest_legend(ax, df, odtest_col, loc="center left",
                   bbox_to_anchor=(1.01, 0.5))
    fig.tight_layout()
    return fig


def make_fig4a(data: dict) -> plt.Figure:
    """Fig 4a — APL silencing on NF: 1 cycle vs 5 cycles."""
    df = data["fig3"].copy()
    cyc_col = "NbCycle" if "NbCycle" in df.columns else "NbCycles"
    df[cyc_col] = df[cyc_col].astype(str)
    cycle_order = sorted(df[cyc_col].unique())
    brackets = {
        cycle_order[0]: [
            ("ShiXIIIxCS", "CSxVT43924", 1.7, "n.s"),
        ],
    }
    if len(cycle_order) > 1:
        brackets[cycle_order[-1]] = [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 1.5, "*"),
            ("ShiXIIIxVT43924", "CSxVT43924", 1.7, "**"),
        ]
    return _faceted_jitter(
        df, cyc_col, cycle_order, brackets,
        ncols=len(cycle_order), figsize=(5 * len(cycle_order), 6),
        ylim=(-0.3, 2.0),
        ylabel="Relative Performance Index (PI)",
        show_legend=True,
    )


def make_fig4b(data: dict) -> plt.Figure:
    """Fig 4b — NP: CS+ / CS– selective APL blocking."""
    df = data["fig5"].copy()
    odtest_col = _odtest_col(df)

    if "Para" in df.columns and df["Para"].nunique() > 1:
        para_order = sorted(df["Para"].unique())
        brackets = {
            "CS+_Bloc": [
                ("ShiXIIIxCS", "CSxVT43924", 1.1, "n.s"),
            ],
            "CS-_Bloc": [
                ("ShiXIIIxCS", "ShiXIIIxVT43924", 0.9, "*"),
                ("ShiXIIIxVT43924", "CSxVT43924", 1.1, "*"),
            ],
        }
        return _faceted_jitter(
            df, "Para", para_order, brackets,
            ncols=len(para_order),
            figsize=(5 * len(para_order), 6),
            ylim=(-0.3, 1.6),
            ylabel="Relative Performance Index (PI)",
            odtest_col=odtest_col,
            show_legend=True,
        )

    fig, ax = plt.subplots(figsize=(6, 6))
    jitter_boxplot(
        ax, df, "Genotype", "IP", GENOTYPE_ORDER,
        hue=odtest_col if odtest_col in df.columns else None,
        hue_palette={"OvOB": "black", "BvOB": "red"},
        hue_markers={"OvOB": "o", "BvOB": "^"},
        ylim=(-0.3, 1.6),
        ylabel="Corrected Performance Index (PI)",
    )
    _odtest_legend(ax, df, odtest_col)
    fig.tight_layout()
    return fig


# ── Fig 5: D2 RNAi constants ───────────────────────────────────────────────────

_D2_GENOTYPE_ORDER = [
    "26001xCS", "26001xVT43924", "CSxVT43924",
    "50621xVT43924", "50621xCS",
]
_D2_FILLS = {
    "26001xCS":      "#ffb3b3",
    "26001xVT43924": "#cc0000",
    "CSxVT43924":    "#c0c0c0",
    "50621xVT43924": "#1e90ff",
    "50621xCS":      "#87ceeb",
}


def make_fig5(data: dict) -> plt.Figure:
    """Fig 5 — D2 receptor RNAi: NF across training cycles."""
    df = data["d2"].copy()
    if "Para" in df.columns:
        nf = df[df["Para"] == "NegativeFeaturing"]
        if not nf.empty:
            df = nf

    cyc_col = "NbCycle" if "NbCycle" in df.columns else "NbCycles"
    df[cyc_col] = df[cyc_col].astype(str)
    cycle_order = sorted(df[cyc_col].unique(),
                         key=lambda s: int("".join(filter(str.isdigit, s)) or "0"))
    geno_order = [g for g in _D2_GENOTYPE_ORDER if g in df["Genotype"].unique()]
    palette = {k: _D2_FILLS.get(k, "#c0c0c0") for k in geno_order}

    fig, ax = plt.subplots(figsize=(max(8, 3 * len(cycle_order)), 6))
    sns.boxplot(
        ax=ax, data=df, x=cyc_col, y="IP", hue="Genotype",
        order=cycle_order, hue_order=geno_order,
        palette=palette, width=0.6, fliersize=0, linewidth=1.2,
        dodge=True,
    )

    # Manual scatter aligned to exact seaborn boxplot dodge positions
    _n = len(geno_order)
    _offsets = (np.arange(_n) - (_n - 1) / 2) * (0.6 / _n)
    _rng = np.random.default_rng(0)
    for _i, _geno in enumerate(geno_order):
        for _j, _cyc in enumerate(cycle_order):
            _mask = (df["Genotype"] == _geno) & (df[cyc_col] == _cyc)
            _yv = df.loc[_mask, "IP"].values
            if len(_yv) == 0:
                continue
            _xv = _j + _offsets[_i] + _rng.uniform(-0.02, 0.02, len(_yv))
            ax.scatter(_xv, _yv, s=12, color="black", alpha=0.65, zorder=3, linewidths=0)

    ax.axhline(0, color="red", linestyle=":", linewidth=2)
    ax.set_ylim(-0.7, 2.2)
    ax.set_ylabel("Relative Performance Index (PI)")
    ax.set_xlabel("Number of cycles")

    handles, labels_leg = ax.get_legend_handles_labels()
    n = len(geno_order)
    ax.legend(handles[:n], labels_leg[:n], title="Genotype",
              loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=9,
              title_fontsize=10)
    apply_theme(ax)

    # Cross-cycle significance brackets at y=1.9
    if len(cycle_order) == 2:
        _n2 = len(geno_order)
        offsets = (np.arange(_n2) - (_n2 - 1) / 2) * (0.6 / _n2)
        dodge_offsets = {g: offsets[i] for i, g in enumerate(geno_order)}
        y_annot, tip = 1.9, 0.06
        for geno, lab in [("26001xCS", ""), ("CSxVT43924", "**"), ("50621xCS", "")]:
            if geno not in dodge_offsets:
                continue
            off = dodge_offsets[geno]
            x0, x1 = 0 + off, 1 + off
            ax.plot([x0, x0, x1, x1],
                    [y_annot - tip, y_annot, y_annot, y_annot - tip],
                    lw=1.2, color="black", clip_on=False)
            if lab:
                ax.text((x0 + x1) / 2, y_annot + 0.02, lab,
                        ha="center", va="bottom", fontsize=14)

    fig.tight_layout()
    return fig


# ══════════════════════════════════════════════════════════════════════════════
# SUPPLEMENTARY FIGURES
# ══════════════════════════════════════════════════════════════════════════════

def make_supp1(data: dict, protocols=("DC", "NF", "NP")) -> plt.Figure:
    """Supp 1 — Gradual-acquisition control: no KC modulation, sub-maximal CS+
    learning rate.  DC and NF improve across trials, NP does not."""
    protocols = list(protocols)
    df = data["supp1_gradual"].copy()
    df = df[df["Protocol"].isin(protocols)]
    df, cyc, cyc_order = _norm_cycle(df)
    palette = _viridis_palette(cyc_order)

    fig, ax = plt.subplots(figsize=(8.5, 5.2))
    sns.boxplot(
        ax=ax, data=df, x="Protocol", y="IP", hue=cyc,
        order=protocols, hue_order=cyc_order,
        palette=palette, fill=False, width=0.62, fliersize=2, linewidth=1.4,
        gap=0.08,
    )
    ax.axhline(0, color="red", linestyle=":", linewidth=2)
    ax.set_xlabel("Protocol")
    ax.set_ylabel("Learning Index (LI)")
    ax.legend(title="NbCycles", loc="center left", bbox_to_anchor=(1.01, 0.5),
              fontsize=9, title_fontsize=10, frameon=False)
    apply_theme(ax)
    fig.tight_layout()
    return fig


def make_supp2(data: dict, protocols=("DC", "NF", "NP")) -> plt.Figure:
    """Supp 2 — Gradual reduction of CS- avoidance across trials (KC-modulation
    model).  The reduction is largest for NP, then NF, then DC, reflecting the
    degree of CS+/CS- representation overlap."""
    protocols = list(protocols)
    df = data["fig1c_kc"].copy()
    df = df[df["Protocol"].isin(protocols)]
    df, cyc, cyc_order = _norm_cycle(df)
    palette = _viridis_palette(cyc_order)

    fig, ax = plt.subplots(figsize=(8.5, 5.2))
    sns.boxplot(
        ax=ax, data=df, x="Protocol", y="CS_min_avoidance", hue=cyc,
        order=protocols, hue_order=cyc_order,
        palette=palette, fill=False, width=0.62, fliersize=2, linewidth=1.4,
        gap=0.08,
    )
    ax.axhline(0, color="red", linestyle=":", linewidth=2)
    ax.set_xlabel("Protocol")
    ax.set_ylabel("Learning Index (LI)")
    ax.set_title("CS− elicited avoidance", fontsize=12)
    ax.legend(title="NbCycles", loc="center left", bbox_to_anchor=(1.01, 0.5),
              fontsize=9, title_fontsize=10, frameon=False)
    apply_theme(ax)
    fig.tight_layout()
    return fig


def make_supp3(data: dict, protocols=("DC", "RL")) -> plt.Figure:
    """Supp 3 — Differential Conditioning followed by Reversal Learning (RL),
    (a) with and (b) without KC activity modulation.  RL is solved only when KC
    modulation is present (RL improves across cycles); without it, RL stays flat."""
    protocols = list(protocols)
    panels = [
        (data["fig1c_kc"].copy(),   "(a) With KC's activity modulation"),
        (data["fig1c_trad"].copy(), "(b) Without KC's activity modulation"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), sharey=True)
    handles = labels = None
    for ax, (df, title) in zip(axes, panels):
        df = df[df["Protocol"].isin(protocols)].copy()
        df, cyc, cyc_order = _norm_cycle(df)
        palette = _viridis_palette(cyc_order)
        sns.boxplot(
            ax=ax, data=df, x="Protocol", y="IP", hue=cyc,
            order=protocols, hue_order=cyc_order,
            palette=palette, fill=False, width=0.62, fliersize=2,
            linewidth=1.4, gap=0.08,
        )
        ax.axhline(0, color="red", linestyle=":", linewidth=2)
        ax.set_title(title, fontsize=12)
        ax.set_xlabel("Protocol")
        ax.set_ylabel("Learning Index (LI)" if ax is axes[0] else "")
        if handles is None:
            handles, labels = ax.get_legend_handles_labels()
        if ax.get_legend() is not None:
            ax.get_legend().remove()
        apply_theme(ax)

    fig.legend(handles, labels, title="NbCycles", loc="center right",
               fontsize=10, title_fontsize=10, frameon=False)
    fig.tight_layout(rect=(0, 0, 0.9, 1.0))
    return fig


def make_supp4(data: dict) -> plt.Figure:
    """Supp 4 — PF / PP: (a) model performance across cycles (positive from the
    first trial, i.e. solvable without APL), (b) behavioural PF / PP with APL
    blocked (no effect: PF one control differs, PP n.s.)."""
    fig, axd = plt.subplot_mosaic(
        [["a", "a"], ["b1", "b2"]], figsize=(11, 9.5),
    )

    # ── (a) model PF / PP by training cycle ────────────────────────────────
    axa = axd["a"]
    dfm = data["fig1c_kc"].copy()
    dfm = dfm[dfm["Protocol"].isin(["PF", "PP"])]
    dfm, cyc, cyc_order = _norm_cycle(dfm)
    sns.boxplot(
        ax=axa, data=dfm, x="Protocol", y="IP", hue=cyc,
        order=["PF", "PP"], hue_order=cyc_order,
        palette=_viridis_palette(cyc_order),
        fill=False, width=0.6, fliersize=2, linewidth=1.4, gap=0.08,
    )
    axa.axhline(0, color="red", linestyle=":", linewidth=2)
    axa.set_xlabel("Protocol")
    axa.set_ylabel("Learning Index (LI)")
    axa.legend(title="NbCycles", loc="center left", bbox_to_anchor=(1.01, 0.5),
               fontsize=9, title_fontsize=10, frameon=False)
    apply_theme(axa)

    # ── (b) behavioural PF / PP with APL blocked ───────────────────────────
    df_beh = data["fig2"].copy()
    beh_brackets = {
        "Positive Featuring":  [("ShiXIIIxCS", "ShiXIIIxVT43924", 1.6, "**")],
        "Positive Patterning": [("ShiXIIIxCS", "CSxVT43924", 1.5, "n.s")],
    }
    for key, para in [("b1", "Positive Featuring"), ("b2", "Positive Patterning")]:
        ax = axd[key]
        sub = df_beh[df_beh["Para"] == para]
        col = _odtest_col(sub)
        jitter_boxplot(
            ax, sub, "Genotype", "IP", GENOTYPE_ORDER,
            hue=col if col in sub.columns else None,
            hue_palette=ODTEST_COLORS, hue_markers=ODTEST_MARKERS,
            ylim=(-0.3, 2.0),
            ylabel="Relative Performance Index (PI)" if key == "b1" else "",
        )
        ax.set_title(para, fontsize=12)
        for x1, x2, y, label in beh_brackets.get(para, []):
            draw_bracket(ax, GENOTYPE_ORDER, x1, x2, y, label)
    _odtest_legend(axd["b2"], df_beh, _odtest_col(df_beh),
                   loc="center left", bbox_to_anchor=(1.01, 0.5))

    fig.tight_layout(rect=(0, 0, 0.9, 1.0), h_pad=2.5)
    for key, letter in [("a", "a)"), ("b1", "b)")]:
        axd[key].annotate(letter, xy=(0, 1), xycoords="axes fraction",
                          xytext=(-58, 8), textcoords="offset points",
                          fontsize=14, fontweight="bold", annotation_clip=False)
    return fig


def make_supp5(data: dict) -> plt.Figure:
    """Supp 5 — APL engagement conditions: never / always / CS– specific."""
    datasets = [
        (data["model_blocked"].copy(),      "APL never engaged"),
        (data["model_kc"].copy(),           "APL always engaged"),
        (data["model_csplus_blocl"].copy(), "APL specifically during CS–"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(24, 6), sharey=True)
    for ax, (df, title) in zip(axes, datasets):
        proto_col = "Protocol"
        cycle_col = "NbCycles" if "NbCycles" in df.columns else "Cycle"
        df[cycle_col] = df[cycle_col].astype(str)
        proto_order = [p for p in ["DC", "NF", "NP", "PF", "PP"]
                       if p in df[proto_col].unique()]
        cycle_order = sorted(df[cycle_col].unique(),
                             key=lambda s: int("".join(filter(str.isdigit, s)) or "0"))
        palette = _viridis_palette(cycle_order)
        sns.boxplot(
            ax=ax, data=df, x=proto_col, y="IP", hue=cycle_col,
            order=proto_order, hue_order=cycle_order,
            palette=palette, fill=False, width=0.6, fliersize=0, linewidth=1.5,
        )
        ax.axhline(0, color="red", linestyle=":", linewidth=2)
        ax.set_title(title, fontsize=12)
        ax.set_xlabel("Protocol")
        ax.set_ylabel("Learning Index (LI)" if ax is axes[0] else "")
        ax.legend(title="Cycles", loc="upper right", fontsize=9)
        apply_theme(ax)
    fig.tight_layout(w_pad=0.3)
    return fig


def make_supp6(data: dict) -> plt.Figure:
    """Supp 6 — Alternative hypotheses b/c/d (hypothesis-a data pending)."""
    # Panels b/c/d come from CSplusCS-Block at the highest NbCycles
    df_cs = data["model_cs_sel"].copy()
    cyc_col = "NbCycles" if "NbCycles" in df_cs.columns else "Cycle"
    df_cs[cyc_col] = df_cs[cyc_col].astype(str)
    max_cyc = sorted(df_cs[cyc_col].unique(),
                     key=lambda s: int("".join(filter(str.isdigit, s)) or "0"))[-1]
    df_cs = df_cs[df_cs[cyc_col] == max_cyc]

    panels = [
        ("Both",    "b — APL inhibited during CS+ and CS–"),
        ("CS plus", "c — APL inhibited during CS+ only"),
        ("CS min",  "d — APL inhibited during CS– only"),
    ]
    proto_order = [p for p in ["DC", "NF", "NP", "PF", "PP"]
                   if p in df_cs["Protocol"].unique()]

    fig, axes = plt.subplots(1, 4, figsize=(20, 6), sharey=True)

    # Panel a: placeholder
    axes[0].text(0.5, 0.5,
                 "a — Two opposing memory traces\n(simulation data pending)",
                 ha="center", va="center", fontsize=10, transform=axes[0].transAxes,
                 bbox=dict(boxstyle="round,pad=0.4", facecolor="#f5f5f5",
                           edgecolor="#cccccc"))
    axes[0].set_axis_off()

    for ax, (cond, title) in zip(axes[1:], panels):
        sub = df_cs[df_cs["Condition"] == cond]
        sns.boxplot(
            ax=ax, data=sub, x="Protocol", y="IP",
            order=proto_order, hue="Protocol", hue_order=proto_order,
            palette={p: "#606060" for p in proto_order},
            fill=False, legend=False, width=0.6, fliersize=0, linewidth=1.5,
        )
        ax.axhline(0, color="red", linestyle=":", linewidth=2)
        ax.set_title(title, fontsize=11)
        ax.set_ylabel("Learning Index (LI)" if ax is axes[1] else "")
        ax.set_xlabel("Protocol")
        ax.set_ylim(-310, 310)
        apply_theme(ax)

    fig.tight_layout(w_pad=0.3)
    return fig


# ── Figure registry ────────────────────────────────────────────────────────────

FIGURES: dict = {
    # Main figures
    "fig1a":  make_fig1a,
    "fig1b":  make_fig1b,
    "fig1c":  make_fig1c,
    "fig2":   make_fig2,
    "fig3":   make_fig3,
    "fig4a":  make_fig4a,
    "fig4b":  make_fig4b,
    "fig5":   make_fig5,
    # Supplementary figures
    "supp1":  make_supp1,
    "supp2":  make_supp2,
    "supp3":  make_supp3,
    "supp4":  make_supp4,
    "supp5":  make_supp5,
    "supp6":  make_supp6,
}
