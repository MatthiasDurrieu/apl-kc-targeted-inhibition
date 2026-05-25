"""All publication figure functions.

Each make_* function accepts the dict returned by load_all_data() and returns
a matplotlib Figure. Call save_figure() to write SVG/PDF/PNG.

Usage:
    from pathlib import Path
    from apl_kc_targeted_inhibition.figures import load_all_data, FIGURES, save_figure
    data = load_all_data(Path("data"))
    fig = FIGURES["fig1_main"](data)
    save_figure(fig, "fig1_main")
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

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
    """Strip whitespace from column names (some sheets have trailing spaces)."""
    df.columns = df.columns.str.strip()
    return df


def load_all_data(data_dir: Path) -> dict:
    """Load all data sources once and return as a named dict of DataFrames."""
    data_dir = Path(data_dir)
    xl = pd.ExcelFile(data_dir / "FigArt2.xlsx")
    return {
        "fig1":           _clean(xl.parse("Fig1 (2)")),
        "fig2":           _clean(xl.parse("Fig2")),
        "fig3":           _clean(xl.parse("Fig3")),
        "fig3_2":         _clean(xl.parse("Fig3_2")),
        "fig5":           _clean(xl.parse("Fig5")),
        "gadtbh":         _clean(xl.parse("GadTbh")),
        "d2":             _clean(xl.parse("D2")),
        "full_behaviour": _clean(xl.parse("FullBehaviour")),
        "model_kc":       _clean(pd.read_excel(data_dir / "Data_inhib_KC.xlsx")),
        "model_blocked":  _clean(pd.read_excel(data_dir / "Data_blocked_APL.xlsx")),
        "model_comp":     _clean(pd.read_excel(data_dir / "Comp_APL.xlsx")),
        "model_cs_sel":   _clean(pd.read_excel(data_dir / "CSplusCS-Block.xlsx")),
    }


# ── Output helpers ─────────────────────────────────────────────────────────────

def save_figure(fig: plt.Figure, name: str, out_dir: Path = Path("figures"), dpi: int = 300):
    """Save figure in SVG, PDF, and PNG formats under out_dir/{fmt}/name.{fmt}."""
    out_dir = Path(out_dir)
    for fmt in ("svg", "pdf", "png"):
        dest = out_dir / fmt
        dest.mkdir(parents=True, exist_ok=True)
        fig.savefig(dest / f"{name}.{fmt}", dpi=dpi, bbox_inches="tight")


# ── Internal helpers ───────────────────────────────────────────────────────────

def _odtest_col(df: pd.DataFrame) -> str:
    """Return the OdTest column name (varies between sheets)."""
    return "OdorsTest" if "OdorsTest" in df.columns else "OdTest"


def _faceted_jitter(df, para_col, para_order, brackets_by_para,
                    ncols, figsize, ylim, ylabel, odtest_col=None):
    """
    Build a multi-panel figure with one panel per para value.
    brackets_by_para: dict mapping para_label → list of (x1, x2, y, label).
    """
    nrows = int(np.ceil(len(para_order) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=figsize, sharey=True)
    axes = np.array(axes).flatten()

    for i, (ax, para) in enumerate(zip(axes, para_order)):
        sub = df[df[para_col] == para]
        col = odtest_col or _odtest_col(sub)
        yl = ylabel if (i % ncols == 0) else ""
        jitter_boxplot(
            ax, sub, "Genotype", "IP", GENOTYPE_ORDER,
            hue=col if col in sub.columns else None,
            hue_palette=ODTEST_COLORS,
            hue_markers=ODTEST_MARKERS,
            ylim=ylim, ylabel=yl,
        )
        ax.set_title(para, fontsize=12, pad=6)
        for x1, x2, y, label in brackets_by_para.get(para, []):
            draw_bracket(ax, GENOTYPE_ORDER, x1, x2, y, label)

    # Hide any unused axes
    for ax in axes[len(para_order):]:
        ax.set_visible(False)

    fig.tight_layout(w_pad=0.3)
    return fig


# ── Behavioral figures ─────────────────────────────────────────────────────────

def make_fig1_main(data: dict) -> plt.Figure:
    """Fig 1 main: DC / NF / NP with APL blocked — no significance brackets."""
    df = data["fig1"].copy()
    para_order = [
        "Differential Conditioning",
        "Negative Featuring",
        "Negative Patterning",
    ]
    return _faceted_jitter(
        df, "Para", para_order, {},
        ncols=3, figsize=(15, 6),
        ylim=(-0.3, 2.0),
        ylabel="Corrected Performance Index (PI)",
    )


def make_fig1_alt(data: dict) -> plt.Figure:
    """Fig 1 Alt: DC / NP only, with significance brackets."""
    df = data["fig1"].copy()
    df = df[df["Para"] != "Negative Featuring"]
    para_order = ["Differential Conditioning", "Negative Patterning"]
    brackets = {
        "Differential Conditioning": [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 1.4, "n.s"),
            ("ShiXIIIxVT43924", "CSxVT43924", 1.5, "n.s"),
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
    )


def make_fig2_main(data: dict) -> plt.Figure:
    """Fig 2 main: SS / PF / PP — no significance brackets."""
    df = data["fig2"].copy()
    para_order = ["Similar Stimuli", "Positive Featuring", "Positive Patterning"]
    return _faceted_jitter(
        df, "Para", para_order, {},
        ncols=3, figsize=(15, 6),
        ylim=(-0.3, 2.0),
        ylabel="Corrected Performance Index (PI)",
    )


def make_fig2_alt(data: dict) -> plt.Figure:
    """Fig 2 Alt: SS / PP only, with significance brackets."""
    df = data["fig2"].copy()
    df = df[df["Para"] != "Positive Featuring"]
    para_order = ["Similar Stimuli", "Positive Patterning"]
    brackets = {
        "Similar Stimuli": [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 0.9, "n.s"),
            ("ShiXIIIxVT43924", "CSxVT43924", 1.0, "n.s"),
            ("ShiXIIIxCS", "CSxVT43924", 1.1, "n.s"),
        ],
        "Positive Patterning": [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 1.1, "n.s"),
            ("ShiXIIIxVT43924", "CSxVT43924", 1.2, "n.s"),
            ("ShiXIIIxCS", "CSxVT43924", 1.3, "n.s"),
        ],
    }
    return _faceted_jitter(
        df, "Para", para_order, brackets,
        ncols=2, figsize=(10, 6),
        ylim=(-0.1, 1.4),
        ylabel="Corrected Performance Index (PI)",
    )


def make_fig3_part1(data: dict) -> plt.Figure:
    """Fig 3 Pt 1: APL effect on NF across 1 cycle vs 5 cycles."""
    df = data["fig3"].copy()
    # Detect NbCycle column (may be 'NbCycle' or 'NbCycles')
    cyc_col = "NbCycle" if "NbCycle" in df.columns else "NbCycles"
    # Normalise to "1 cycle" / "5 cycles" strings
    df[cyc_col] = df[cyc_col].astype(str)
    cycle_order = sorted(df[cyc_col].unique())
    brackets = {
        cycle_order[0]: [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 1.4, "n.s"),
            ("ShiXIIIxVT43924", "CSxVT43924", 1.5, "n.s"),
            ("ShiXIIIxCS", "CSxVT43924", 1.6, "n.s"),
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
    )


def make_fig3_part1_1C(data: dict) -> plt.Figure:
    """Fig 3 Pt 1 (1 cycle only): APL effect on NF at 1 cycle training."""
    df = data["fig3"].copy()
    cyc_col = "NbCycle" if "NbCycle" in df.columns else "NbCycles"
    df[cyc_col] = df[cyc_col].astype(str)
    cycle_vals = sorted(df[cyc_col].unique())
    df = df[df[cyc_col] == cycle_vals[0]]

    fig, ax = plt.subplots(figsize=(6, 6))
    jitter_boxplot(
        ax, df, "Genotype", "IP", GENOTYPE_ORDER,
        hue=_odtest_col(df), hue_palette=ODTEST_COLORS, hue_markers=ODTEST_MARKERS,
        ylim=(-0.3, 2.0),
        ylabel="Relative Performance Index (PI)",
    )
    draw_bracket(ax, GENOTYPE_ORDER, "ShiXIIIxCS", "ShiXIIIxVT43924", 1.4, "n.s")
    draw_bracket(ax, GENOTYPE_ORDER, "ShiXIIIxVT43924", "CSxVT43924", 1.5, "n.s")
    draw_bracket(ax, GENOTYPE_ORDER, "ShiXIIIxCS", "CSxVT43924", 1.6, "n.s")
    ax.set_title(f"APL silencing — NF {cycle_vals[0]}", fontsize=12)
    fig.tight_layout()
    return fig


def make_fig3_part2(data: dict) -> plt.Figure:
    """Fig 3 Pt 2: APL effect on NP with CS+ vs CS- selective blocking."""
    df = data["fig3_2"].copy()
    phase_col = "PhaseBloc"
    phase_order = [p for p in ["CSminus_Bloc", "CSplus_Bloc"] if p in df[phase_col].unique()]
    if not phase_order:
        phase_order = sorted(df[phase_col].unique())
    brackets = {
        "CSminus_Bloc": [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 1.2, "**"),
            ("ShiXIIIxVT43924", "CSxVT43924", 1.1, "*"),
        ],
        "CSplus_Bloc": [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 1.0, "n.s"),
            ("ShiXIIIxVT43924", "CSxVT43924", 1.1, "n.s"),
            ("ShiXIIIxCS", "CSxVT43924", 1.2, "n.s"),
        ],
    }
    return _faceted_jitter(
        df, phase_col, phase_order, brackets,
        ncols=2, figsize=(10, 6),
        ylim=(-0.3, 1.6),
        ylabel="Relative Performance Index (PI)",
    )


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


def make_fig4_part1(data: dict) -> plt.Figure:
    """Fig 4 Pt 1: GAD / TBH RNAi knockdown — NF paradigm."""
    df = data["gadtbh"].copy()
    odtest_col = _odtest_col(df)
    order = [g for g in _GADTBH_ORDER if g in df["Genotype"].unique()]

    fig, ax = plt.subplots(figsize=(11, 6))
    jitter_boxplot(
        ax, df, "Genotype", "IP", order,
        hue=odtest_col,
        hue_palette={"OvOB": "black", "BvOB": "red"},
        hue_markers={"OvOB": "o", "BvOB": "^"},
        box_palette={k: _GADTBH_FILLS.get(k, "#c0c0c0") for k in order},
        ylim=(-0.7, 1.2),
        ylabel="Corrected Performance Index (PI)",
    )
    for x1, x2, y, label in [
        ("CSxGAD_RNAi",     "VT43924xGAD_RNAi", 0.6, "**"),
        ("VT43924xGAD_RNAi","VT43924xCS",        0.8, "**"),
        ("CSxGAD_RNAi",     "VT43924xCS",        1.0, "**"),
        ("VT43924xCS",      "CSxTBH_RNAi",       1.1, "n.s"),
    ]:
        if x1 in order and x2 in order:
            draw_bracket(ax, order, x1, x2, y, label)
    fig.tight_layout()
    return fig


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


def make_fig4_part2(data: dict) -> plt.Figure:
    """Fig 4 Pt 2: D2 receptor RNAi — NF across cycle repetitions."""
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
    # Manual scatter with exact boxplot dodge offsets — seaborn's stripplot
    # uses a different internal dodge width, causing the fan-out artefact.
    # seaborn boxplot with width=0.6 places n boxes at (i-(n-1)/2) * width/n.
    _n = len(geno_order)
    _offsets = (np.arange(_n) - (_n - 1) / 2) * (0.6 / _n)  # e.g. ±0.24 for n=5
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
    ax.set_ylabel("Corrected Performance Index (PI)")
    ax.set_xlabel("Number of cycles")

    # Deduplicate legend and move out of plot area
    handles, labels_leg = ax.get_legend_handles_labels()
    n = len(geno_order)
    ax.legend(handles[:n], labels_leg[:n], title="Genotype", loc="upper right", fontsize=9)
    apply_theme(ax)

    # Cross-cycle significance brackets (x-positions use seaborn's linspace dodge)
    # seaborn places n boxes from -width/2 to +width/2 → step = width/(n-1)
    if len(cycle_order) == 2:
        _n2 = len(geno_order)
        offsets = (np.arange(_n2) - (_n2 - 1) / 2) * (0.6 / _n2)
        dodge_offsets = {g: offsets[i] for i, g in enumerate(geno_order)}
        y_annot = 1.9
        tip = 0.06
        for geno, lab in [("26001xCS", ""), ("CSxVT43924", "**"), ("50621xCS", "")]:
            if geno not in dodge_offsets:
                continue
            off = dodge_offsets[geno]
            x0, x1 = 0 + off, 1 + off
            ax.plot([x0, x0, x1, x1], [y_annot - tip, y_annot, y_annot, y_annot - tip],
                    lw=1.2, color="black", clip_on=False)
            if lab:
                ax.text((x0 + x1) / 2, y_annot + 0.02, lab,
                        ha="center", va="bottom", fontsize=14)

    fig.tight_layout()
    return fig


def make_fig5(data: dict) -> plt.Figure:
    """Fig 5: NP — CS+/CS- selective blocking."""
    df = data["fig5"].copy()
    odtest_col = _odtest_col(df)

    if "Para" in df.columns and df["Para"].nunique() > 1:
        para_order = sorted(df["Para"].unique())
        brackets = {
            "CS+_Bloc": [
                ("ShiXIIIxCS", "ShiXIIIxVT43924", 0.9, "n.s"),
                ("ShiXIIIxVT43924", "CSxVT43924", 1.0, "n.s"),
                ("ShiXIIIxCS", "CSxVT43924", 1.1, "n.s"),
            ],
            "CS-_Bloc": [
                ("ShiXIIIxCS", "ShiXIIIxVT43924", 0.9, "*"),
                ("ShiXIIIxVT43924", "CSxVT43924", 1.1, "*"),
                ("ShiXIIIxCS", "CSxVT43924", 1.3, "n.s"),
            ],
        }
        return _faceted_jitter(
            df, "Para", para_order, brackets,
            ncols=len(para_order),
            figsize=(5 * len(para_order), 6),
            ylim=(-0.3, 1.6),
            ylabel="Corrected Performance Index (PI)",
            odtest_col=odtest_col,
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
    fig.tight_layout()
    return fig


def make_fig_full(data: dict) -> plt.Figure:
    """Full Behaviour figure: all 6 paradigms in a 3×2 panel grid."""
    df = data["full_behaviour"].copy()
    para_order = [
        "Differential Conditioning",
        "Negative Featuring",
        "Negative Patterning",
        "Positive Featuring",
        "Positive Patterning",
        "Similar Stimuli",
    ]
    brackets = {
        "Differential Conditioning": [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 1.4, "n.s"),
            ("ShiXIIIxVT43924", "CSxVT43924", 1.5, "n.s"),
            ("ShiXIIIxCS", "CSxVT43924", 1.6, "n.s"),
        ],
        "Negative Featuring": [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 1.5, "*"),
            ("ShiXIIIxVT43924", "CSxVT43924", 1.7, "**"),
        ],
        "Negative Patterning": [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 0.8, "*"),
            ("ShiXIIIxVT43924", "CSxVT43924", 0.9, "*"),
        ],
        "Positive Featuring":  [("ShiXIIIxCS", "ShiXIIIxVT43924", 1.6, "**")],
        "Positive Patterning": [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 1.3, "n.s"),
            ("ShiXIIIxVT43924", "CSxVT43924", 1.4, "n.s"),
            ("ShiXIIIxCS", "CSxVT43924", 1.5, "n.s"),
        ],
        "Similar Stimuli": [
            ("ShiXIIIxCS", "ShiXIIIxVT43924", 1.2, "n.s"),
            ("ShiXIIIxVT43924", "CSxVT43924", 1.3, "n.s"),
            ("ShiXIIIxCS", "CSxVT43924", 1.4, "n.s"),
        ],
    }
    return _faceted_jitter(
        df, "Para", para_order, brackets,
        ncols=2, figsize=(12, 15),
        ylim=(-0.3, 2.0),
        ylabel="Relative Performance Index (PI)",
    )


# ── Model figures ──────────────────────────────────────────────────────────────

def _viridis_palette(levels) -> dict:
    """Map sorted levels to viridis colors."""
    colors = plt.cm.viridis(np.linspace(0.1, 0.9, len(levels)))
    return {lv: tuple(c) for lv, c in zip(levels, colors)}


def _model_boxplot_by_cycle(df, title) -> plt.Figure:
    """Grouped boxplot: x=Protocol, hue=NbCycles (viridis)."""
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
        ax=ax, data=df, x=proto_col, y="IP", hue=cycle_col,
        order=proto_order, hue_order=cycle_order,
        palette=palette, fill=False, width=0.6, fliersize=0, linewidth=1.5,
    )
    ax.axhline(0, color="red", linestyle=":", linewidth=2)
    ax.set_title(title, fontsize=13)
    ax.set_ylabel("Learning Index (LI)")
    ax.set_xlabel("Protocol")
    ax.legend(title="Cycles", loc="upper right", fontsize=10)
    apply_theme(ax)
    fig.tight_layout()
    return fig


def make_model_kc_activity(data: dict) -> plt.Figure:
    """Model: KC-level performance across protocols and training repetitions."""
    return _model_boxplot_by_cycle(
        data["model_kc"].copy(),
        "Effect of KC activity through trial repetition",
    )


def make_model_blocked_apl(data: dict) -> plt.Figure:
    """Model: performance when APL is blocked."""
    return _model_boxplot_by_cycle(
        data["model_blocked"].copy(),
        "KC activity through trial repetition — APL blocked",
    )


def make_model_comp_protocols(data: dict) -> plt.Figure:
    """Model: normal vs APL-blocked comparison at 5 cycles, all protocols."""
    df = data["model_comp"].copy()
    cycle_col = "NbCycles" if "NbCycles" in df.columns else "Cycle"

    # Filter to last (highest) cycle
    vals = sorted(df[cycle_col].unique(),
                  key=lambda s: int("".join(filter(str.isdigit, str(s))) or "0"))
    df = df[df[cycle_col] == vals[-1]]

    proto_order = [p for p in ["DC", "NF", "NP", "PF", "PP"]
                   if p in df["Protocol"].unique()]
    cond_order = [c for c in ["Control", "APL blocked"]
                  if c in df["Condition"].unique()]
    if not cond_order:
        cond_order = sorted(df["Condition"].unique())
    cond_palette = dict(zip(cond_order, ["#404040", "#cc0000"]))

    fig, axes = plt.subplots(1, len(proto_order),
                             figsize=(4 * len(proto_order), 6), sharey=True)
    axes = np.array(axes).flatten()

    for ax, proto in zip(axes, proto_order):
        sub = df[df["Protocol"] == proto]
        sns.boxplot(
            ax=ax, data=sub, x="Condition", y="IP",
            order=cond_order, hue="Condition", hue_order=cond_order,
            palette=cond_palette, fill=False, legend=False,
            width=0.6, fliersize=0, linewidth=1.5,
        )
        ax.axhline(0, color="red", linestyle=":", linewidth=2)
        ax.set_title(f"Simulated {proto}", fontsize=12)
        ax.set_ylim(-310, 310)
        ax.set_ylabel("Learning Index (LI)" if ax is axes[0] else "")
        ax.set_xlabel("")
        apply_theme(ax)

    fig.tight_layout(w_pad=0.3)
    return fig


def make_model_cs_selectivity(data: dict) -> plt.Figure:
    """Model: CS+/CS- selective APL inhibition on NP at 5 cycles."""
    df = data["model_cs_sel"].copy()

    if "Protocol" in df.columns:
        nps = df[df["Protocol"] == "NP"]
        if not nps.empty:
            df = nps

    cycle_col = "NbCycles" if "NbCycles" in df.columns else "Cycle"
    vals = sorted(df[cycle_col].unique(),
                  key=lambda s: int("".join(filter(str.isdigit, str(s))) or "0"))
    df = df[df[cycle_col] == vals[-1]]

    cond_order = [c for c in ["CS min", "CS plus", "Both"]
                  if c in df["Condition"].unique()]
    if not cond_order:
        cond_order = sorted(df["Condition"].unique())
    cond_palette = {"CS min": "#404040", "CS plus": "#cc0000", "Both": "#a0a0a0"}

    fig, ax = plt.subplots(figsize=(7, 6))
    sns.boxplot(
        ax=ax, data=df, x="Condition", y="IP",
        order=cond_order, hue="Condition", hue_order=cond_order,
        palette={c: cond_palette.get(c, "#808080") for c in cond_order},
        fill=False, legend=False, width=0.6, fliersize=0, linewidth=1.5,
    )
    ax.axhline(0, color="red", linestyle=":", linewidth=2)
    ax.set_title("Simulated selective APL inhibition — NP", fontsize=13)
    ax.set_xlabel("APL inhibition phase")
    ax.set_ylabel("Learning Index (LI)")
    ax.set_ylim(-310, 310)
    apply_theme(ax)
    fig.tight_layout()
    return fig


# ── Figure registry ────────────────────────────────────────────────────────────

FIGURES: dict = {
    "fig1_main":             make_fig1_main,
    "fig1_alt":              make_fig1_alt,
    "fig2_main":             make_fig2_main,
    "fig2_alt":              make_fig2_alt,
    "fig3_part1":            make_fig3_part1,
    "fig3_part1_1C":         make_fig3_part1_1C,
    "fig3_part2":            make_fig3_part2,
    "fig4_part1":            make_fig4_part1,
    "fig4_part2":            make_fig4_part2,
    "fig5":                  make_fig5,
    "fig_full":              make_fig_full,
    "model_kc_activity":     make_model_kc_activity,
    "model_blocked_apl":     make_model_blocked_apl,
    "model_comp_protocols":  make_model_comp_protocols,
    "model_cs_selectivity":  make_model_cs_selectivity,
}
