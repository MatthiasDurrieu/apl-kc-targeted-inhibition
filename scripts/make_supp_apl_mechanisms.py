#!/usr/bin/env python
"""Supplementary figure: 3 × 3 grid — coding context × CS− plasticity mechanism.

ROWS = CS− weight-plasticity mechanism added progressively:
  Row 1: Baseline — approach MBON conditioning only (lr_cs+ / no CS− plasticity);
          all three columns are identical (dense PAPL=1)
  Row 2: + Avoidance MBON depression (lr_cs−=0.05)
          CS− presentations weaken avoidance KC→MBON weights → CS− appears less aversive
  Row 3: + Targeted KC→MBON inhibition via APL (cr_cs−=0.10)
          APL selectively depresses CS−-active KC→MBON weights over cycles

COLUMNS = KC coding context during training:
  Col 1: APL CS−-selective  — APL suppressed during CS+ (PAPL=1), active during CS− (PAPL=6)
  Col 2: Dense coding       — PAPL=1 everywhere, no sparse coding benefit; papl_test=1
  Col 3: Sparse coding      — PAPL=6 symmetric; R3C3 = full model (default.toml)

NOTE on test PAPL:
  Dense cells (C2) use papl_test=1 (same as training) to avoid training/test KC-population
  mismatch that collapses the CS+ avoidance signal.
  Sparse and APL-asymmetric cells (C1, C3) use papl_test=6 (biological sparse test).

NOTE on KC potentiation (cr_cs_plus):
  Not used in any cell — no known biological mechanism supports it.
  The positive trial effect for DC/NF arises from avoidance MBON depression (lr_cs−).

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
    "No CS− plasticity (baseline)\n"
    "(approach MBON conditioning only; PAPL=1; all columns identical)",

    "Avoidance MBON depression\n"
    "(lr_cs−=0.05: CS− weakens avoidance KC→MBON weights)",

    "Avoidance MBON + targeted KC→MBON inhibition\n"
    "(cr_cs−=0.10: APL depresses CS−-active weights; R3C3 = full model)",
]

COL_LABELS = [
    "APL CS−-selective coding\n"
    "(PAPL=1 during CS+, PAPL=6 during CS−; APL only engaged for CS−)",

    "Dense coding\n"
    "(PAPL=1 throughout; no sparse coding benefit)",

    "Sparse coding\n"
    "(PAPL=6 symmetric; R3C3 = full model)",
]

# ── Parameter constants ────────────────────────────────────────────────────────

_SPARSE_PAPL = 6.0
_DENSE_PAPL  = 1.0
_LR_M  = 0.12   # lr_cs_minus: approach MBON re-potentiation rate (app_repot mode)
_CR_M  = 0.10   # cr_cs_minus: targeted KC→MBON inhibition rate via APL

# ── 9 cells (row, col) → SimConfig field overrides ────────────────────────────

CELLS = {
    # ── Row 1: Baseline — all three columns identical ────────────────────────
    (0, 0): dict(papl_test=_DENSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_DENSE_PAPL,
                 lr_cs_minus=0.0, cr_cs_minus=0.0, cr_cs_plus=0.0),
    (0, 1): dict(papl_test=_DENSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_DENSE_PAPL,
                 lr_cs_minus=0.0, cr_cs_minus=0.0, cr_cs_plus=0.0),
    (0, 2): dict(papl_test=_DENSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_DENSE_PAPL,
                 lr_cs_minus=0.0, cr_cs_minus=0.0, cr_cs_plus=0.0),

    # ── Row 2: + Avoidance MBON depression (lr_cs_minus) ─────────────────────
    # C1: APL CS−-selective (dense CS+, sparse CS−) + avoidance MBON depression
    (1, 0): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_SPARSE_PAPL,
                 lr_cs_minus=_LR_M, cr_cs_minus=0.0, cr_cs_plus=0.0),
    # C2: Dense + avoidance MBON depression only
    (1, 1): dict(papl_test=_DENSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_DENSE_PAPL,
                 lr_cs_minus=_LR_M, cr_cs_minus=0.0, cr_cs_plus=0.0),
    # C3: Sparse + avoidance MBON depression only
    (1, 2): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=_SPARSE_PAPL, papl_cs_minus=_SPARSE_PAPL,
                 lr_cs_minus=_LR_M, cr_cs_minus=0.0, cr_cs_plus=0.0),

    # ── Row 3: + Targeted KC→MBON inhibition (cr_cs_minus via APL) ───────────
    # C1: APL CS−-selective + both mechanisms
    (2, 0): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_SPARSE_PAPL,
                 lr_cs_minus=_LR_M, cr_cs_minus=_CR_M, cr_cs_plus=0.0),
    # C2: Dense + both mechanisms
    (2, 1): dict(papl_test=_DENSE_PAPL, papl_cs_plus=_DENSE_PAPL, papl_cs_minus=_DENSE_PAPL,
                 lr_cs_minus=_LR_M, cr_cs_minus=_CR_M, cr_cs_plus=0.0),
    # C3: Sparse + both mechanisms = FULL MODEL (default.toml)
    (2, 2): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=_SPARSE_PAPL, papl_cs_minus=_SPARSE_PAPL,
                 lr_cs_minus=_LR_M, cr_cs_minus=_CR_M, cr_cs_plus=0.0),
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
        "CS− weight plasticity mechanisms × KC coding context — olfactory discrimination\n"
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
