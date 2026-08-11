#!/usr/bin/env python
"""Component decomposition of the CS--driven modulation.

The model's CS- rule has two components acting on the KCs that the non-reinforced
stimulus activates:

  1. targeted inhibition   -- depression of the per-KC output gain      (cr_cs_minus)
  2. synaptic potentiation -- potentiation of the KC->MBON_approach weight (lr_cs_minus)

This script runs the full model with each component enabled alone, with both, and
with neither (the traditional model), and plots simulated learning across the five
conditioning paradigms.  It shows that the two components are not redundant: they
have complementary dependence on the representational overlap between CS+ and CS-.

Usage:  uv run python scripts/run_component_decomposition.py [--trials 100]
Output: figures/{pdf,png,svg}/supp_component_decomposition.*
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from apl_kc_targeted_inhibition.model.config import SimConfig
from apl_kc_targeted_inhibition.model.simulation import run_one_fly

# Parameter values of configs/default.toml
CR_CS_MINUS = 0.10   # targeted inhibition (KC output gain depression)
LR_CS_MINUS = 0.12   # KC->MBON_approach potentiation

VARIANTS = [
    ("Neither (traditional model)",   0.0,          0.0),
    ("Targeted inhibition only",      CR_CS_MINUS,  0.0),
    ("Synaptic potentiation only",    0.0,          LR_CS_MINUS),
    ("Both (full model)",             CR_CS_MINUS,  LR_CS_MINUS),
]

COLORS = ["#9e9e9e", "#1b7837", "#762a83", "#000000"]
STYLES = [":", "--", "-.", "-"]

PARADIGMS = [
    ("DC", "Differential Conditioning"),
    ("NF", "Feature-Negative Discrimination"),
    ("NP", "Negative Patterning"),
    ("PF", "Feature-Positive Discrimination"),
    ("PP", "Positive Patterning"),
]


def base_config(trials: int, **over) -> SimConfig:
    """configs/default.toml, overridable."""
    params = dict(
        gl=49, pn_per_gl=3, n_gl=0.69, compound_spike_t=0.40,
        n_kc=2000, connect=0.046,
        papl_test=6.0, papl_cs_minus=6.0, papl_cs_plus=6.0,
        spike_threshold=1.2, apl_inhib=0.0, cr_apl=0.0,
        lr_cs_plus=1.0, cr_cs_plus=0.0,
        cs_minus_mode="app_repot",
        cycles=5, trials=trials,
    )
    params.update(over)
    return SimConfig(**params)


def run_variant(cr_m: float, lr_m: float, trials: int, connect: float) -> pd.DataFrame:
    cfg = base_config(trials, cr_cs_minus=cr_m, lr_cs_minus=lr_m, connect=connect)
    rows = []
    for t in range(cfg.trials):
        rows += run_one_fly(t, cfg, seed=t)
    return pd.DataFrame(
        [{"cycle": r.cycle, "protocol": r.protocol.value, "ip": r.ip} for r in rows]
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--trials", type=int, default=100)
    ap.add_argument("--connect", type=float, default=0.046,
                    help="PN->KC connection probability (default: the "
                         "configs/default.toml value used for every other figure)")
    ap.add_argument("--out", default="figures")
    args = ap.parse_args()

    results = {
        label: run_variant(cr_m, lr_m, args.trials, args.connect)
        for label, cr_m, lr_m in VARIANTS
    }

    # 2 x 3 grid: five paradigms plus a dedicated legend panel, so the figure
    # stays legible at \linewidth in the manuscript.
    fig, axgrid = plt.subplots(2, 3, figsize=(12.5, 7.4), sharey=True)
    axes = axgrid.flatten()
    legend_ax = axes[5]

    for ax, (code, title) in zip(axes, PARADIGMS):
        for (label, _, _), color, style in zip(VARIANTS, COLORS, STYLES):
            sub = results[label]
            sub = sub[sub.protocol == code]
            g = sub.groupby("cycle").ip
            mean = g.mean()
            sem = g.std() / np.sqrt(g.count())
            ax.plot(mean.index, mean.values, style, color=color, lw=2,
                    marker="o", ms=4.5, label=label)
            ax.fill_between(mean.index, mean - sem, mean + sem,
                            color=color, alpha=0.13, linewidth=0)
        ax.axhline(0, color="red", ls=":", lw=1.6)
        ax.set_title(title, fontsize=11)
        ax.set_xlabel("Conditioning cycle")
        ax.set_xticks(range(1, 6))
        ax.spines[["top", "right"]].set_visible(False)

    for ax in (axes[0], axes[3]):
        ax.set_ylabel("Learning Index (LI)")

    # Sixth cell carries the legend on its own.
    handles, labels = axes[0].get_legend_handles_labels()
    legend_ax.axis("off")
    legend_ax.legend(handles, labels, fontsize=10, frameon=False,
                     loc="center", title="Model variant")
    fig.tight_layout()

    out = Path(args.out)
    for fmt in ("pdf", "png", "svg"):
        d = out / fmt
        d.mkdir(parents=True, exist_ok=True)
        fig.savefig(d / f"supp_component_decomposition.{fmt}", dpi=300,
                    bbox_inches="tight")

    # numeric summary, for the text
    print(f"\nmean LI per cycle (n={args.trials} simulated flies, connect={args.connect})\n")
    for code, title in PARADIGMS:
        print(f"{title}")
        for label, _, _ in VARIANTS:
            sub = results[label]
            m = sub[sub.protocol == code].groupby("cycle").ip.mean()
            chg = (m.iloc[-1] - m.iloc[0]) / abs(m.iloc[0]) * 100 if abs(m.iloc[0]) > 1e-9 else float("nan")
            print(f"   {label:30s} " + " ".join(f"{v:6.1f}" for v in m.values)
                  + f"   c1->c5 {chg:+7.0f}%")
        print()


if __name__ == "__main__":
    main()
