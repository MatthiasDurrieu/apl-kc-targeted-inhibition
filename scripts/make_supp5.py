#!/usr/bin/env python
"""Supplementary Fig S5 — dissecting APL's two contributions.

3 x 3 grid of DC / NF / NP performance across 5 training cycles.

ROWS  = when APL is engaged:
  R1  APL never engaged            (no sparse coding, no KC modulation)
  R2  APL always engaged           (during CS+ and CS-)
  R3  APL engaged only during CS-  (inhibited during CS+, i.e. the biological case)

COLUMNS = which APL function is active:
  C1  Sparse coding alone          (divisive inhibition; no across-trial KC plasticity)
  C2  Targeted KC modulation alone (across-trial KC->MBON plasticity; dense code, no sparse coding)
  C3  Sparse coding + KC modulation (both)

Message: sparse coding alone is flat across trials and cannot solve NP (even when
CS--selective); KC modulation alone (dense code) is not sufficient either; only the
combination (R3C3, the biological model) solves NP through repetition.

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
    "APL never engaged",
    "APL always engaged",
    "APL engaged only during CS−",
]
COL_LABELS = [
    "Sparse coding alone",
    "Targeted KC modulation alone",
    "Sparse coding + targeted KC modulation",
]

# 9 cells (row, col) -> full SimConfig field overrides.
# Parameterisation transcribed from the interactive explorer (app/explorer.py),
# which encodes the intended physics:
#   * Sparse coding      = APL divisive inhibition (PAPL = 6 vs 1).
#   * KC modulation      = KC->MBON weight plasticity on APL-active KCs.
#   * "APL always engaged" applies KC depression SYMMETRICALLY during CS+ AND CS-
#     (cr_cs_minus and cr_cs_plus_inhib): this is HARMFUL and collapses the cell.
#   * "APL only during CS-" applies targeted CS- inhibition + approach-MBON
#     re-potentiation only (the biological / full model).
_BASE = dict(spike_threshold=1.2, lr_cs_plus=1.0, cr_cs_plus=0.0)


def _cell(papl, cr_m=0.0, cr_pi=0.0, lr_m=0.0, mode="av_mbon"):
    pt, pp, pm = papl                 # (test, cs_plus, cs_minus)
    return dict(_BASE, papl_test=pt, papl_cs_plus=pp, papl_cs_minus=pm,
                cr_cs_minus=cr_m, cr_cs_plus_inhib=cr_pi, lr_cs_minus=lr_m,
                cs_minus_mode=mode)


_BASELINE = _cell((1, 1, 1))                      # dense, no plasticity
CELLS = {
    # Row 1 — APL never engaged: identical baseline in all three columns
    (0, 0): _BASELINE, (0, 1): _BASELINE, (0, 2): _BASELINE,
    # Row 2 — APL always engaged (symmetric KC depression during CS+ AND CS-).
    # cr_m/lr_m/mode match row 3 exactly (paper's rates); only cr_pi>0 (CS+ also
    # depressed) distinguishes "always" from "CS--only", so the comparison
    # isolates timing rather than mixing it with a different depression rate.
    (1, 0): _cell((6, 6, 6)),                                  # sparse coding alone
    (1, 1): _cell((1, 1, 1), cr_m=0.10, cr_pi=0.10, lr_m=0.12,
                  mode="app_repot"),                            # KC modulation alone (dense)
    (1, 2): _cell((6, 6, 6), cr_m=0.10, cr_pi=0.10, lr_m=0.12,
                  mode="app_repot"),                            # both
    # Row 3 — APL engaged only during CS- (targeted CS- inhibition + re-potentiation)
    (2, 0): _cell((6, 1, 6)),                                  # sparse coding alone (CS--selective)
    (2, 1): _cell((1, 1, 1), cr_m=0.10, lr_m=0.12, mode="app_repot"),  # KC modulation alone
    (2, 2): _cell((6, 6, 6), cr_m=0.10, lr_m=0.12, mode="app_repot"),  # both = full model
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


def main():
    cycles_str = [str(c) for c in range(1, CYCLES + 1)]
    results = {}
    print(f"Running 9 cells x {TRIALS} flies each ...")
    for (r, c), ov in CELLS.items():
        df = run_cell(ov)
        results[(r, c)] = df
        vals = {p: (df[(df.Protocol == p) & (df.NbCycles == "1")]["IP"].median(),
                    df[(df.Protocol == p) & (df.NbCycles == "5")]["IP"].median())
                for p in PROTOS}
        print(f"  R{r+1}C{c+1}: " + "  ".join(
            f"{p}:{v[0]:+.0f}->{v[1]:+.0f}" for p, v in vals.items()))

    palette = {str(c): tuple(plt.cm.viridis(x))
               for c, x in zip(range(1, CYCLES + 1), np.linspace(0.1, 0.9, CYCLES))}

    fig, axes = plt.subplots(3, 3, figsize=(14, 11), squeeze=False, sharey=True)
    for r in range(3):
        for c in range(3):
            ax = axes[r][c]
            sub = results[(r, c)]
            sub = sub[sub["Protocol"].isin(PROTOS)]
            sns.boxplot(
                ax=ax, data=sub, x="Protocol", y="IP", hue="NbCycles",
                order=PROTOS, hue_order=cycles_str, palette=palette,
                fill=False, fliersize=0, linewidth=1.2, width=0.62, gap=0.08,
            )
            ax.axhline(0, color="red", lw=1.0, ls=":")
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            if ax.get_legend() is not None:
                ax.get_legend().remove()
            if r == 0:
                ax.set_title(COL_LABELS[c], fontsize=11, fontweight="bold", pad=10)
            ax.set_ylabel("Learning Index (LI)" if c == 0 else "")
            ax.set_xlabel("Protocol" if r == 2 else "")
            ax.set_xticklabels(
                [_XTICK.get(t.get_text(), t.get_text()) for t in ax.get_xticklabels()],
                fontweight="bold")
            # panel letter a) .. i) (row-major)
            ax.text(0.02, 0.97, f"{chr(97 + r * 3 + c)})",
                    transform=ax.transAxes, fontsize=12, fontweight="bold",
                    va="top", ha="left")
        # row label at the far left
        axes[r][0].annotate(
            ROW_LABELS[r], xy=(0, 0.5), xycoords="axes fraction",
            xytext=(-70, 0), textcoords="offset points",
            rotation=90, ha="center", va="center", fontsize=12, fontweight="bold",
            annotation_clip=False,
        )

    handles = [plt.Line2D([0], [0], color=palette[str(c)], lw=2.5, label=str(c))
               for c in range(1, CYCLES + 1)]
    fig.legend(handles=handles, title="NbCycles", loc="center right",
               fontsize=10, title_fontsize=11, frameon=False)

    fig.tight_layout(rect=(0.02, 0, 0.92, 1.0))

    out = Path("figures")
    for fmt in ("svg", "pdf", "png"):
        (out / fmt).mkdir(parents=True, exist_ok=True)
        fig.savefig(out / fmt / f"supp5.{fmt}", dpi=200, bbox_inches="tight")
    print("Saved -> figures/{svg,pdf,png}/supp5")


if __name__ == "__main__":
    main()
