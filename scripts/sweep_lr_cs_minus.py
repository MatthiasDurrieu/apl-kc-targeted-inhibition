#!/usr/bin/env python
"""Sweep lr_cs_minus and find parameters matching paper's qualitative criteria:
  - NF: IP > 0 at cycle 1, increases with cycles
  - NP: IP < 0 at cycle 1, crosses 0 by cycle 5
  - RL: IP < 0 at cycle 1, crosses 0 by cycle 5  (after 5 DC pre-training cycles)

Run from repo root:
    uv run python scripts/sweep_lr_cs_minus.py
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from apl_kc_targeted_inhibition.model import (
    SimConfig, run_simulation, results_to_dataframe,
)

TRIALS = 200
CYCLES = 5
N_JOBS = -1
PROTOS = ["DC", "NF", "NP", "RL"]

LR_VALUES = [0.0, 0.05, 0.10, 0.15, 0.20, 0.30]
COLORS    = plt.cm.plasma(np.linspace(0.1, 0.85, len(LR_VALUES)))


def run_lr(lr: float) -> pd.DataFrame:
    base = SimConfig.from_toml("configs/default.toml")
    base.trials    = TRIALS
    base.cycles    = CYCLES
    base.n_jobs      = N_JOBS
    base.lr_cs_minus = lr
    base.mbon_mode   = "two"
    df = results_to_dataframe(run_simulation(base))
    df["NbCycles"] = df["NbCycles"].astype(int)
    df["lr"] = lr
    return df


def mean_se(df, proto):
    sub = df[df["Protocol"] == proto].groupby("NbCycles")["IP"]
    return sub.mean().reindex(range(1, CYCLES + 1)), sub.sem().reindex(range(1, CYCLES + 1))


def main():
    cycles = list(range(1, CYCLES + 1))

    # ── run sweep ──────────────────────────────────────────────────────────────
    all_dfs = []
    print(f"{'lr':>5}  {'DC c1':>7} {'DC c5':>7}  {'NF c1':>7} {'NF c5':>7}  {'NP c1':>7} {'NP c5':>7}  {'RL c1':>7} {'RL c5':>7}  NP✓ RL✓")
    for lr in LR_VALUES:
        df = run_lr(lr)
        all_dfs.append(df)

        def m(p, c):
            return df[(df.Protocol == p) & (df.NbCycles == c)]["IP"].mean()

        np_cross = m("NP", 1) < 0 and m("NP", 5) > 0
        rl_cross = m("RL", 1) < 0 and m("RL", 5) > 0
        print(
            f"{lr:5.2f}  "
            f"{m('DC',1):+7.1f} {m('DC',5):+7.1f}  "
            f"{m('NF',1):+7.1f} {m('NF',5):+7.1f}  "
            f"{m('NP',1):+7.1f} {m('NP',5):+7.1f}  "
            f"{m('RL',1):+7.1f} {m('RL',5):+7.1f}  "
            f"{'✓' if np_cross else '✗'}   {'✓' if rl_cross else '✗'}"
        )

    # ── figure ────────────────────────────────────────────────────────────────
    fig, axes = plt.subplots(1, len(PROTOS), figsize=(4.5 * len(PROTOS), 4.5), sharey=False)

    for ax, proto in zip(axes, PROTOS):
        for df, color, lr in zip(all_dfs, COLORS, LR_VALUES):
            m, se = mean_se(df, proto)
            ax.fill_between(cycles, m - se, m + se, alpha=0.15, color=color)
            ax.plot(cycles, m, "o-", color=color, lw=2, ms=4, label=f"lr={lr:.2f}")
        ax.axhline(0, color="red", lw=1.2, ls=":")
        ax.set_title(proto, fontsize=12, fontweight="bold")
        ax.set_xlabel("Training cycle")
        ax.set_xticks(cycles)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if ax is axes[0]:
            ax.set_ylabel("IP (model units)")

    axes[-1].legend(title="lr_cs−", fontsize=8, loc="best")
    fig.suptitle(
        f"lr_cs_minus sweep  (two_asym MBON, {TRIALS} flies)\n"
        "Target: NP and RL cross zero (start < 0, end > 0)",
        fontsize=11
    )
    fig.tight_layout()

    out = Path("figures")
    (out / "svg").mkdir(parents=True, exist_ok=True)
    (out / "png").mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "svg" / "lr_sweep.svg", bbox_inches="tight")
    fig.savefig(out / "png" / "lr_sweep.png", dpi=150, bbox_inches="tight")
    print("\nSaved → figures/{svg,png}/lr_sweep")


if __name__ == "__main__":
    main()
