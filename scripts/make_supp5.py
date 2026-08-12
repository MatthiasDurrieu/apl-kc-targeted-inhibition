#!/usr/bin/env python
"""Supplementary Fig S5 — dissecting APL's two contributions.

7 panels: one control plus a 3 x 2 grid of DC / NF / NP performance across
5 training cycles.

PANEL a — APL never engaged (no sparse coding, no KC modulation at all).
This is the only condition where "which function APL performs" is moot, so
unlike the previous version of this figure it is shown once, not once per
column.

GRID ROWS = which APL function is active:
  Sparse coding alone           (divisive inhibition; no across-trial KC plasticity)
  Targeted KC modulation alone  (across-trial KC->MBON plasticity; dense code, no sparse coding)
  Sparse coding + KC modulation (both, i.e. the full model)

GRID COLUMNS = when APL is engaged:
  Throughout training (during CS+ and CS-)
  Only during CS-  (inhibited during CS+, i.e. the biological/Liu-consistent case)

Panel b (sparse coding alone, engaged throughout) is the paper's Fig. 1 base
model; panel g (both mechanisms, engaged only during CS-) is Fig. 1's full
model. Both are highlighted with a coloured border in the figure.

Message: sparse coding alone is flat across trials and cannot solve NP (even
when CS--selective, panel c); targeted KC modulation alone (dense code) helps
but leaves the compound poorly separated from its elements (panels d, e); only
the combination, gated to CS- (panel g), solves NP through repetition.

Parameters:
  Sparse coding  = APL divisive inhibition  -> PAPL = 6 (engaged) vs 1 (not)
  KC modulation  = CS- KC->MBON plasticity  -> cr_cs_minus = 0.10, lr_cs_minus = 0.12
Simulations are seeded per fly, so reproducible.

Run:  uv run python scripts/make_supp5.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns

from apl_kc_targeted_inhibition.model import (
    SimConfig, run_simulation, results_to_dataframe,
)

TRIALS = 100
CYCLES = 5
PROTOS = ["DC", "NF", "NP"]
_XTICK = {"NF": "FND", "PF": "FPD"}   # paper terminology on the x-axis

ROW_LABELS = [
    "Sparse coding alone",
    "Targeted KC modulation alone",
    "Sparse coding + targeted KC modulation",
]
COL_LABELS = [
    "Engaged throughout training\n(CS+ and CS−)",
    "Engaged only during CS−",
]

# Highlighted cells linking this figure back to Fig. 1's two named models.
HIGHLIGHTS = {
    (0, 0): ("#1b9e77", "= Fig. 1 base model"),
    (2, 1): ("#d95f02", "= Fig. 1 full model"),
}

_BASE = dict(spike_threshold=1.2, lr_cs_plus=1.0, cr_cs_plus=0.0)


def _cell(papl, cr_m=0.0, cr_pi=0.0, lr_m=0.0, mode="av_mbon"):
    pt, pp, pm = papl                 # (test, cs_plus, cs_minus)
    return dict(_BASE, papl_test=pt, papl_cs_plus=pp, papl_cs_minus=pm,
                cr_cs_minus=cr_m, cr_cs_plus_inhib=cr_pi, lr_cs_minus=lr_m,
                cs_minus_mode=mode)


BASELINE = _cell((1, 1, 1))            # APL never engaged: dense code, no plasticity

# (mechanism row, engagement col) -> SimConfig overrides.
# Engagement col 0 = "throughout training" applies KC depression SYMMETRICALLY
# during CS+ AND CS- (cr_cs_minus and cr_cs_plus_inhib): this is HARMFUL and
# collapses the CS+/CS- contrast. Col 1 = "only during CS-" applies targeted
# CS- inhibition + approach-MBON re-potentiation only (the biological case).
GRID = {
    (0, 0): _cell((6, 6, 6)),                                           # sparse coding, throughout
    (0, 1): _cell((6, 1, 6)),                                           # sparse coding, CS- only
    (1, 0): _cell((1, 1, 1), cr_m=0.10, cr_pi=0.10, lr_m=0.12,
                  mode="app_repot"),                                    # targeted alone, throughout
    (1, 1): _cell((1, 1, 1), cr_m=0.10, lr_m=0.12, mode="app_repot"),   # targeted alone, CS- only
    (2, 0): _cell((6, 6, 6), cr_m=0.10, cr_pi=0.10, lr_m=0.12,
                  mode="app_repot"),                                    # both, throughout
    (2, 1): _cell((6, 6, 6), cr_m=0.10, lr_m=0.12, mode="app_repot"),   # both, CS- only (= full model)
}


def run_cell(overrides: dict):
    cfg = SimConfig.from_toml("configs/default.toml")
    for k, v in overrides.items():
        setattr(cfg, k, v)
    cfg.trials = TRIALS
    cfg.n_jobs = -1
    df = results_to_dataframe(run_simulation(cfg))
    df["NbCycles"] = df["NbCycles"].astype(str)
    return df


def _plot_panel(ax, df, letter, palette, show_ylabel, show_xlabel):
    sub = df[df["Protocol"].isin(PROTOS)]
    sns.boxplot(
        ax=ax, data=sub, x="Protocol", y="IP", hue="NbCycles",
        order=PROTOS, hue_order=[str(c) for c in range(1, CYCLES + 1)],
        palette=palette, fill=False, fliersize=0, linewidth=1.2, width=0.62, gap=0.08,
    )
    ax.axhline(0, color="red", lw=1.0, ls=":")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if ax.get_legend() is not None:
        ax.get_legend().remove()
    ax.set_ylabel("Learning Index (LI)" if show_ylabel else "")
    ax.set_xlabel("Protocol" if show_xlabel else "")
    ax.set_xticklabels(
        [_XTICK.get(t.get_text(), t.get_text()) for t in ax.get_xticklabels()],
        fontweight="bold")
    ax.text(0.02, 0.97, f"{letter})", transform=ax.transAxes, fontsize=12,
            fontweight="bold", va="top", ha="left")


def main():
    print("Running baseline (APL never engaged) ...")
    baseline_df = run_cell(BASELINE)

    print(f"Running 6 grid cells x {TRIALS} flies each ...")
    grid_results = {}
    for (r, c), ov in GRID.items():
        df = run_cell(ov)
        grid_results[(r, c)] = df
        vals = {p: (df[(df.Protocol == p) & (df.NbCycles == "1")]["IP"].median(),
                    df[(df.Protocol == p) & (df.NbCycles == "5")]["IP"].median())
                for p in PROTOS}
        print(f"  row{r+1}col{c+1}: " + "  ".join(
            f"{p}:{v[0]:+.0f}->{v[1]:+.0f}" for p, v in vals.items()))

    palette = {str(c): tuple(plt.cm.viridis(x))
               for c, x in zip(range(1, CYCLES + 1), np.linspace(0.1, 0.9, CYCLES))}

    fig = plt.figure(figsize=(11, 15))
    gs = fig.add_gridspec(4, 2, height_ratios=[1, 1, 1, 1], hspace=0.55, wspace=0.25)

    # Panel a: baseline. All 7 data panels share its y-axis for direct comparison.
    ax_a = fig.add_subplot(gs[0, 0])
    _plot_panel(ax_a, baseline_df, "a", palette, show_ylabel=True, show_xlabel=False)
    ax_a.set_title("APL never engaged", fontsize=11, fontweight="bold", pad=10)

    # Cycle-colour legend goes in the otherwise-empty slot next to panel a.
    ax_legend = fig.add_subplot(gs[0, 1])
    ax_legend.axis("off")
    handles = [plt.Line2D([0], [0], color=palette[str(c)], lw=2.5, label=str(c))
               for c in range(1, CYCLES + 1)]
    ax_legend.legend(handles=handles, title="Training cycle", loc="center",
                      fontsize=10, title_fontsize=11, frameon=False)

    letters = "bcdefg"
    for r in range(3):
        for c in range(2):
            letter = letters[r * 2 + c]
            ax = fig.add_subplot(gs[r + 1, c], sharey=ax_a)
            df = grid_results[(r, c)]
            _plot_panel(ax, df, letter, palette, show_ylabel=(c == 0), show_xlabel=(r == 2))
            if r == 0:
                ax.set_title(COL_LABELS[c], fontsize=11, fontweight="bold", pad=10)
            if c == 0:
                ax.annotate(
                    ROW_LABELS[r], xy=(0, 0.5), xycoords="axes fraction",
                    xytext=(-65, 0), textcoords="offset points",
                    rotation=90, ha="center", va="center", fontsize=11,
                    fontweight="bold", annotation_clip=False,
                )
            if (r, c) in HIGHLIGHTS:
                color, label = HIGHLIGHTS[(r, c)]
                for spine in ax.spines.values():
                    spine.set_visible(True)
                    spine.set_edgecolor(color)
                    spine.set_linewidth(2.5)
                ax.text(0.98, 0.97, label, transform=ax.transAxes, fontsize=8.5,
                        fontweight="bold", color=color, ha="right", va="top")

    out = Path("figures")
    for fmt in ("svg", "pdf", "png"):
        (out / fmt).mkdir(parents=True, exist_ok=True)
        fig.savefig(out / fmt / f"supp5.{fmt}", dpi=200, bbox_inches="tight")
    print("Saved -> figures/{svg,pdf,png}/supp5")


if __name__ == "__main__":
    main()
