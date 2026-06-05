#!/usr/bin/env python
"""Supplementary figure: 3 × 3 grid — APL engagement timing × KC plasticity type.

Each cell shows DC / NF / NP across 5 training cycles as boxplots
(x = Protocol, hue = NbCycles, viridis-coloured — matches main model figure style).

NOTE on test PAPL: Dense-coding cells (R1, R2C2, R3C2) use papl_test = PAPL_train = 1
as an explicit modelling choice — this isolates the mechanism in a consistent coding
context.  All sparse-coding cells use papl_test = 6.  In the real model (R3C3) APL
is always on at test (PAPL=6), which is the only biologically grounded condition.

ROWS = KC weight-plasticity direction during conditioning:
  Row 1: No mechanism — PAPL=1 (dense) everywhere, cr=0; all 3 columns identical
  Row 2: Symmetric     — same KC depression treatment for CS+ and CS−
  Row 3: Asymmetric    — targeted: CS− depressed, CS+ potentiated (APL engaged CS− only)

COLUMNS = PAPL + plasticity combination:
  Col 1: Sparse coding only  — PAPL=6 for CS−, PAPL=1 for CS+ (APL only CS−), cr=0
  Col 2: Dense + KC plasticity — PAPL=1 everywhere (no sparse); symmetric in R2, asymmetric in R3
  Col 3: Sparse + KC plasticity — PAPL=6 everywhere; symmetric in R2, full model in R3

Row 3 Col 3 = full model (default.toml); matches Data_inhib_KC.xlsx ground truth.

Run from repo root:
    uv run python scripts/make_supp_apl_mechanisms.py
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from apl_kc_targeted_inhibition.model import (
    SimConfig, run_simulation, results_to_dataframe,
)

# ── Layout ─────────────────────────────────────────────────────────────────────

TRIALS = 200
CYCLES = 5
PROTOS  = ["DC", "NF", "NP"]

ROW_LABELS = [
    "No mechanism\n(dense PAPL=1 everywhere, cr=0 — all columns identical)",
    "Symmetric KC plasticity\n(equal CS+ and CS− treatment, dense in C2 / sparse in C3)",
    "Asymmetric KC plasticity\n(targeted CS− depression + CS+ potentiation)",
]
COL_LABELS = [
    "Sparse coding only\n(APL engaged CS− only: PAPL=1 CS+, PAPL=6 CS−; cr=0)",
    "Dense + KC weight plasticity\n(PAPL=1; symmetric depression in R2, targeted in R3)",
    "Sparse + KC weight plasticity\n(PAPL=6; symmetric in R2 / full model in R3)",
]

# ── 9 parameter overrides (row, col) → dict of SimConfig field overrides ───────

_SPARSE_PAPL = 6.0
_DENSE_PAPL  = 1.0

CELLS = {
    # ── Row 1: No APL — baseline, all three cells identical ───────────────────
    (0, 0): dict(papl_test=_DENSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_DENSE_PAPL,
                 cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0),
    (0, 1): dict(papl_test=_DENSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_DENSE_PAPL,
                 cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0),
    (0, 2): dict(papl_test=_DENSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_DENSE_PAPL,
                 cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0),

    # ── Row 2: Symmetric mechanisms (same for CS+ and CS−) ───────────────────
    # C1: sparse coding only (PAPL=6, no KC weight plasticity → flat IP)
    (1, 0): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=_SPARSE_PAPL, papl_cs_minus=_SPARSE_PAPL,
                 cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0),
    # C2: dense + symmetric KC depression (PAPL=1; both CS+ and CS− erode KcCoef)
    #     → IP decreases over cycles; NP starts negative, improves toward zero
    (1, 1): dict(papl_test=_DENSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_DENSE_PAPL,
                 cr_cs_minus=0.3, cr_cs_plus=0.0, cr_cs_plus_inhib=0.3),
    # C3: sparse + symmetric KC depression (PAPL=6; both CS+ and CS− erode KcCoef)
    #     → IP decreases over cycles; NP near zero (sparse ≈ decorrelated)
    (1, 2): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=_SPARSE_PAPL, papl_cs_minus=_SPARSE_PAPL,
                 cr_cs_minus=0.3, cr_cs_plus=0.0, cr_cs_plus_inhib=0.3),

    # ── Row 3: Targeted / asymmetric version of each column mechanism ─────────
    # C1: APL only during CS− (dense CS+, sparse CS−) — sparse coding is the CS−-selective mech
    (2, 0): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_SPARSE_PAPL,
                 cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0),
    # C2: dense + asymmetric KC plasticity (same cr as R3C3, only PAPL differs)
    #     DC/NF ceiling effect; NP starts near zero, crosses positive over cycles
    (2, 1): dict(papl_test=_DENSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_DENSE_PAPL,
                 cr_cs_minus=0.3, cr_cs_plus=0.1, cr_cs_plus_inhib=0.0),
    # C3: sparse + asymmetric KC modulation; papl_cs_plus=5.9 (APL slightly reduced during CS+
    #     vs 6.0 during CS−); at the KC spike threshold this is enough to produce measurable
    #     APL asymmetry while keeping training/test KC populations consistent.
    (2, 2): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=5.9, papl_cs_minus=_SPARSE_PAPL,
                 cr_cs_minus=0.3, cr_cs_plus=0.1, cr_cs_plus_inhib=0.0),
}


# ── Helpers ────────────────────────────────────────────────────────────────────

def run_cell(overrides: dict) -> pd.DataFrame:
    base = SimConfig.from_toml("configs/default.toml")
    for k, v in overrides.items():
        setattr(base, k, v)
    base.trials = TRIALS
    base.n_jobs  = -1
    df = results_to_dataframe(run_simulation(base))
    df["NbCycles"] = df["NbCycles"].astype(str)
    return df


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    cycles_str = [str(c) for c in range(1, CYCLES + 1)]
    n_rows, n_cols = 3, 3

    print(f"Running {n_rows * n_cols} cells × {TRIALS} flies each …\n")
    results = {}
    for (r, c), overrides in CELLS.items():
        df = run_cell(overrides)
        results[(r, c)] = df
        vals = {p: (df[(df.Protocol==p)&(df.NbCycles=="1")]["IP"].mean(),
                    df[(df.Protocol==p)&(df.NbCycles=="5")]["IP"].mean())
                for p in PROTOS}
        print(f"  R{r+1}C{c+1}: " + "  ".join(
            f"{p}:{v[0]:+.0f}→{v[1]:+.0f}" for p, v in vals.items()))

    print()

    palette = {str(c): tuple(plt.cm.viridis(x))
               for c, x in zip(range(1, CYCLES + 1),
                                np.linspace(0.1, 0.9, CYCLES))}

    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(4.5 * n_cols, 4.0 * n_rows),
        squeeze=False,
        sharey=True,
    )

    for r in range(n_rows):
        for c in range(n_cols):
            ax = axes[r][c]
            df = results[(r, c)]
            sub = df[df["Protocol"].isin(PROTOS)]

            sns.boxplot(
                ax=ax,
                data=sub,
                x="Protocol",
                y="IP",
                hue="NbCycles",
                order=PROTOS,
                hue_order=cycles_str,
                palette=palette,
                fill=False,
                fliersize=0,
                linewidth=1.2,
                width=0.6,
            )

            ax.axhline(0, color="red", lw=1.0, ls=":")
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)

            ax.get_legend().remove()

            if r == 0:
                ax.set_title(COL_LABELS[c], fontsize=9, fontweight="bold")
            if c == 0:
                ax.set_ylabel(ROW_LABELS[r] + "\n\nIP (model units)", fontsize=8)
            else:
                ax.set_ylabel("")
            ax.set_xlabel("Protocol" if r == n_rows - 1 else "")

    # Shared cycle legend on top-right cell
    ax_leg = axes[0][n_cols - 1]
    handles = [
        plt.Line2D([0], [0], color=palette[str(c)], lw=2, label=f"Cycle {c}")
        for c in range(1, CYCLES + 1)
    ]
    ax_leg.legend(handles=handles, title="Training cycle",
                  fontsize=7, title_fontsize=7, loc="upper right", frameon=False)

    fig.suptitle(
        "APL engagement pattern × KC weight plasticity — effect on olfactory discrimination\n"
        f"(box = IQR, whiskers = 1.5 IQR; {TRIALS} flies; DC / NF / NP)",
        fontsize=10, y=1.01,
    )
    fig.tight_layout()

    out = Path("figures")
    (out / "svg").mkdir(parents=True, exist_ok=True)
    (out / "png").mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "svg" / "supp_apl_mechanisms.svg", bbox_inches="tight")
    fig.savefig(out / "png" / "supp_apl_mechanisms.png", dpi=150, bbox_inches="tight")
    print("Saved → figures/{svg,png}/supp_apl_mechanisms")


if __name__ == "__main__":
    main()
