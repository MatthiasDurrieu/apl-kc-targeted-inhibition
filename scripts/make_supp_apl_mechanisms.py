#!/usr/bin/env python
"""Supplementary figure: 3 × 3 grid — APL engagement × APL function.

Each cell shows DC / NF / NP across 5 training cycles as boxplots
(x = Protocol, hue = NbCycles, viridis-coloured — matches main model figure style).

ROWS = APL engagement pattern:
  Row 1: APL never engaged     — PAPL=1 always; no KC plasticity (baseline)
  Row 2: APL always engaged    — PAPL=6 for both CS+ and CS−
  Row 3: APL inhibited during CS+ — PAPL=1 during CS+, PAPL=6 during CS−
                                    (dense CS+ over-recruits KCs; the proposed mechanism)

COLUMNS = which APL function is active:
  Col 1: Sparse coding only       — no KC plasticity (cr=0); MBON_R trains once → flat IP across cycles
  Col 2: Targeted inhibition only — no sparse coding (PAPL=1 CS−); KC depression via cr_cs_minus
  Col 3: Both                     — sparse CS− (PAPL=6) + targeted inhibition = the default model

Key contrasts:
  R2C1 = R3C1 (no KC plasticity, CS− timing irrelevant → same flat IP, lower than Row 1)
  R2C2 = R3C2 (dense PAPL=1 everywhere removes row effect)
  R3C3: dense CS+ + sparse CS− + targeted inh → the default mechanism; best performance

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
    "APL never engaged\n(no sparse coding,\nno targeted inh.)",
    "APL always engaged\n(CS+ and CS−)",
    "APL inhibited during CS+\n(dense CS+, sparse CS−)",
]
COL_LABELS = [
    "Sparse coding only\n(no targeted inh.)",
    "Targeted inhibition only\n(cr_cs+ = 0)",
    "Both\n(targeted inh. + KC potentiation)",
]

# ── 9 parameter overrides (row, col) → dict of SimConfig field overrides ───────

_SPARSE_PAPL = 6.0
_DENSE_PAPL  = 1.0

CELLS = {
    # ── Row 1: APL never (dense everywhere, no KC plasticity) ─────────────────
    (0, 0): dict(papl_test=_DENSE_PAPL,  papl_cs_plus=_DENSE_PAPL,  papl_cs_minus=_DENSE_PAPL,
                 cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0),
    (0, 1): dict(papl_test=_DENSE_PAPL,  papl_cs_plus=_DENSE_PAPL,  papl_cs_minus=_DENSE_PAPL,
                 cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0),
    (0, 2): dict(papl_test=_DENSE_PAPL,  papl_cs_plus=_DENSE_PAPL,  papl_cs_minus=_DENSE_PAPL,
                 cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0),

    # ── Row 2: APL always (PAPL=6 for both CS+ and CS−) ───────────────────────
    # Col 1: sparse coding only — MBON_R trains once (cycle 1), no KC plasticity → flat IP
    (1, 0): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=_SPARSE_PAPL, papl_cs_minus=_SPARSE_PAPL,
                 cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0),
    # Col 2: targeted inhibition only, no sparse — dense (PAPL=1), KC depression in both directions
    #         starts from Row-1 level, converges → 0 as all KcCoef depleted
    (1, 1): dict(papl_test=_DENSE_PAPL,  papl_cs_plus=_DENSE_PAPL,  papl_cs_minus=_DENSE_PAPL,
                 cr_cs_minus=0.3, cr_cs_plus=0.0, cr_cs_plus_inhib=0.3),
    # Col 3: both — sparse (PAPL=6) + KC depression in both directions
    #         starts lower than R2C2 (sparse = fewer KCs), also converges → 0
    (1, 2): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=_SPARSE_PAPL, papl_cs_minus=_SPARSE_PAPL,
                 cr_cs_minus=0.3, cr_cs_plus=0.0, cr_cs_plus_inhib=0.3),

    # ── Row 3: APL inhibited during CS+ (dense CS+, sparse CS−) ──────────────
    # Col 1: no KC plasticity — dense CS+ over-depresses MBON_app broadly →
    #         large overlap with CS− → DC≈0, NF/NP negative
    (2, 0): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=_DENSE_PAPL,  papl_cs_minus=_SPARSE_PAPL,
                 cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0),
    # Col 2: targeted inhibition only (cr_cs_minus, no KC potentiation) —
    #         sparse CS− keeps targeted inhibition selective; no cr_cs_plus
    (2, 1): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=_DENSE_PAPL,  papl_cs_minus=_SPARSE_PAPL,
                 cr_cs_minus=0.3, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0),
    # Col 3: both — default model (papl_cs_plus=5.5, sparse CS−, targeted inhibition)
    #         moderate CS+ APL gives focused training; cr_cs_minus selectively depresses CS−
    (2, 2): dict(papl_test=_SPARSE_PAPL, papl_cs_plus=5.5,           papl_cs_minus=_SPARSE_PAPL,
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
        "Effect of APL engagement timing × function on olfactory learning\n"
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
