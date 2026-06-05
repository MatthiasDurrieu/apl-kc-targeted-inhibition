#!/usr/bin/env python
"""Side-by-side comparison of the two CS− plasticity models.

Left  — av_mbon   : lr_cs_minus depresses avoidance MBON weights during CS−/no-US.
                    Two-MBON model. Choice = Σ(MBON_app − MBON_av) × rKC × kc_coef.

Right — app_repot : lr_cs_minus re-potentiates approach MBON weights above baseline.
                    One-MBON model. MBON_av frozen at 1, so at test:
                    Choice = Σ(MBON_app − 1) × rKC × kc_coef.

Both use identical parameter values (default.toml: lr_cs_minus=0.05, cr_cs_minus=0.10).
Only the CS− plasticity target differs.

Run from repo root:
    uv run python scripts/compare_cs_minus_modes.py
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

TRIALS  = 300
CYCLES  = 5
PROTOS  = ["DC", "NF", "NP"]

# Calibrated lr_cs_minus per mode — both matched to the same reference trajectories.
# app_repot needs ~2.4× higher lr because it acts through a single shared MBON channel
# (mbon_app) rather than two independent ones, making it less efficient per unit lr.
MODES = {
    "av_mbon":   ("Two-MBON: avoidance MBON depression\n"
                  "(lr_cs−=0.05 depresses MBON_av for CS−-active KCs)",
                  0.05),
    "app_repot": ("One-MBON: approach MBON re-potentiation\n"
                  "(lr_cs−=0.12 re-potentiates MBON_app above baseline for CS−-active KCs)",
                  0.12),
}


def run_mode(mode: str, lr_cs_minus: float) -> pd.DataFrame:
    cfg = SimConfig.from_toml("configs/default.toml")
    cfg.trials = TRIALS
    cfg.n_jobs  = -1
    cfg.cs_minus_mode = mode
    cfg.lr_cs_minus   = lr_cs_minus
    df = results_to_dataframe(run_simulation(cfg))
    df["NbCycles"] = df["NbCycles"].astype(str)
    df["mode"] = mode
    return df


def main():
    print("Running both CS− plasticity modes …")
    dfs = {}
    for mode, (label, lr_m) in MODES.items():
        print(f"  {mode} (lr_cs_minus={lr_m}) …", end=" ", flush=True)
        dfs[mode] = run_mode(mode, lr_m)
        vals = {
            p: (
                dfs[mode][(dfs[mode].Protocol == p) & (dfs[mode].NbCycles == "1")]["IP"].median(),
                dfs[mode][(dfs[mode].Protocol == p) & (dfs[mode].NbCycles == "5")]["IP"].median(),
            )
            for p in PROTOS
        }
        print("  ".join(f"{p}: {v[0]:+.0f}→{v[1]:+.0f}" for p, v in vals.items()))
    print("  ref         DC: +59→+74  NF: +30→+38  NP: +8→+19")

    cycles_str = [str(c) for c in range(1, CYCLES + 1)]
    palette = {
        str(c): tuple(plt.cm.viridis(x))
        for c, x in zip(range(1, CYCLES + 1), np.linspace(0.1, 0.9, CYCLES))
    }

    fig, axes = plt.subplots(
        len(PROTOS), len(MODES),
        figsize=(5.0 * len(MODES), 4.0 * len(PROTOS)),
        sharey="row",
        squeeze=False,
    )

    for col, (mode, (label, _lr)) in enumerate(MODES.items()):
        df = dfs[mode]
        for row, proto in enumerate(PROTOS):
            ax = axes[row][col]
            sub = df[df["Protocol"] == proto]

            sns.boxplot(
                ax=ax,
                data=sub,
                x="Protocol",
                y="IP",
                hue="NbCycles",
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

            if row == 0:
                ax.set_title(label, fontsize=10, fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"{proto}\n\nIP (model units)", fontsize=9)
            else:
                ax.set_ylabel("")

            ax.set_xlabel("Protocol" if row == len(PROTOS) - 1 else "")

            # Annotate median cycle-1 and cycle-5
            for c_str, xoff in [("1", -0.22), ("5", 0.22)]:
                med = sub[sub.NbCycles == c_str]["IP"].median()
                ax.text(
                    0 + xoff, med, f"{med:+.0f}",
                    ha="center", va="bottom" if med >= 0 else "top",
                    fontsize=7, color=palette[c_str],
                )

    # Shared legend
    handles = [
        plt.Line2D([0], [0], color=palette[str(c)], lw=2, label=f"Cycle {c}")
        for c in range(1, CYCLES + 1)
    ]
    axes[0][-1].legend(
        handles=handles, title="Training cycle",
        fontsize=7, title_fontsize=7, loc="upper right", frameon=False,
    )

    fig.suptitle(
        "CS− plasticity mode comparison  ·  cr_cs−=0.10  ·  "
        "lr_cs− calibrated per mode (av_mbon=0.05, app_repot=0.12)  ·  "
        f"{TRIALS} flies",
        fontsize=10, y=1.01,
    )
    fig.tight_layout()

    out = Path("figures")
    (out / "svg").mkdir(parents=True, exist_ok=True)
    (out / "png").mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "svg" / "compare_cs_minus_modes.svg", bbox_inches="tight")
    fig.savefig(out / "png" / "compare_cs_minus_modes.png", dpi=150, bbox_inches="tight")
    print("\nSaved → figures/{svg,png}/compare_cs_minus_modes")


if __name__ == "__main__":
    main()
