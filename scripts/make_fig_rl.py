#!/usr/bin/env python
"""Reversal Learning figure — DC vs RL, with and without targeted inhibition.

Layout: 2 panels side by side, shared y-axis.
  Left  (with targeted inhibition)  : DC and RL boxplots on the same axes
  Right (no targeted inhibition)    : DC and RL boxplots on the same axes

RL protocol: fly is pre-trained for `cycles` DC cycles (A+ / B−), then trained
for `cycles` reversal cycles (B+ / A−).  IP_RL = Choice_A − Choice_B
(positive = correctly reversed, i.e. now avoids B).

Run from repo root:
    uv run python scripts/make_fig_rl.py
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

# ── Configuration ──────────────────────────────────────────────────────────────

TRIALS = 200
CYCLES = 5
N_JOBS = -1

CONDITIONS = [
    dict(
        label="With targeted inhibition\n(cr_cs− = 0.3)",
        config="configs/default.toml",
    ),
    dict(
        label="Without targeted inhibition\n(sparse coding only, cr_cs− = 0)",
        config="configs/sparse_coding_only.toml",
    ),
]


# ── Helpers ────────────────────────────────────────────────────────────────────

def run_condition(cfg_path: str) -> pd.DataFrame:
    base = SimConfig.from_toml(cfg_path)
    base.trials = TRIALS
    base.cycles = CYCLES
    base.n_jobs = N_JOBS
    df = results_to_dataframe(run_simulation(base))
    df["NbCycles"] = df["NbCycles"].astype(str)
    return df


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    cycles_str = [str(c) for c in range(1, CYCLES + 1)]
    palette = {str(c): tuple(plt.cm.viridis(x))
               for c, x in zip(range(1, CYCLES + 1),
                                np.linspace(0.1, 0.9, CYCLES))}

    print(f"Running {len(CONDITIONS)} conditions × {TRIALS} flies …\n")
    dfs = []
    for cond in CONDITIONS:
        df = run_condition(cond["config"])
        dfs.append(df)
        label = cond["label"].replace("\n", " ")
        for proto in ["DC", "RL"]:
            c1 = df[(df.Protocol == proto) & (df.NbCycles == "1")]["IP"].mean()
            c5 = df[(df.Protocol == proto) & (df.NbCycles == "5")]["IP"].mean()
            cross = "✓ crosses 0" if c1 < 0 < c5 else ("pos" if c1 > 0 else "neg→neg")
            print(f"  {label} | {proto}: {c1:+.1f} → {c5:+.1f}  {cross}")
        print()

    # ── Figure ────────────────────────────────────────────────────────────────
    fig, axes = plt.subplots(
        1, len(CONDITIONS),
        figsize=(4.5 * len(CONDITIONS), 4.0),
        sharey=True,
    )

    for col_i, (cond, df) in enumerate(zip(CONDITIONS, dfs)):
        ax = axes[col_i]
        sub = df[df["Protocol"].isin(["DC", "RL"])]

        sns.boxplot(
            ax=ax,
            data=sub,
            x="Protocol",
            y="IP",
            hue="NbCycles",
            order=["DC", "RL"],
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
        ax.set_title(cond["label"], fontsize=9, fontweight="bold")
        ax.set_xlabel("Protocol" if col_i == len(CONDITIONS) - 1 else "", fontsize=9)
        if col_i == 0:
            ax.set_ylabel("IP (model units)", fontsize=8.5)
        else:
            ax.set_ylabel("")

        ax.get_legend().remove()

    # Shared cycle legend on top-right cell
    ax_leg = axes[len(CONDITIONS) - 1]
    handles = [
        plt.Line2D([0], [0], color=palette[str(c)], lw=2, label=f"Cycle {c}")
        for c in range(1, CYCLES + 1)
    ]
    ax_leg.legend(handles=handles, title="Training cycle",
                  fontsize=7, title_fontsize=7, loc="upper right", frameon=False)

    fig.suptitle(
        "Reversal Learning requires targeted inhibition\n"
        f"(box = IQR, whiskers = 1.5 IQR; {TRIALS} flies; "
        f"RL pre-trained with {CYCLES} DC cycles)",
        fontsize=11, y=1.01,
    )
    fig.tight_layout()

    out = Path("figures")
    (out / "svg").mkdir(parents=True, exist_ok=True)
    (out / "png").mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "svg" / "fig_rl.svg", bbox_inches="tight")
    fig.savefig(out / "png" / "fig_rl.png", dpi=150, bbox_inches="tight")
    print("Saved → figures/{svg,png}/fig_rl")


if __name__ == "__main__":
    main()
