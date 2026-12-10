#!/usr/bin/env python
"""Component decomposition of the CS--driven modulation.

The model's CS- rule has two components acting on the KCs that the non-reinforced
stimulus activates:

  1. targeted inhibition   -- depression of the per-KC output gain      (cr_cs_minus)
  2. synaptic potentiation -- potentiation of the KC->MBON_approach weight (lr_cs_minus)

This script runs the full model with each component enabled alone (holding the
other at zero), and quantifies, for each of the five conditioning paradigms, how
much each component alone contributes to the repetition-driven improvement in
Learning Index across the five training cycles. It shows that the two components
are not redundant: they have complementary dependence on the representational
overlap between CS+ and CS-, and only the combination (targeted inhibition
dominating in Negative Patterning, synaptic potentiation dominating in
Differential Conditioning) reproduces the full behavioural pattern (see Fig 1c
and the main text for the combined-model result).

Left panel: for each paradigm and component, the per-fly relative change in
Learning Index from cycle 1 to cycle 5, (LI_cycle5 - LI_cycle1) / |mean LI at
cycle 1|, expressed as a percentage and shown as a boxplot (N=100 simulated
flies). Right panel: the same quantity's mean and 95% bootstrap confidence
interval, as a compact forest-plot summary -- this is the number quoted in the
main text ("targeted inhibition ... crucial for Negative Patterning").

Usage:  uv run python scripts/run_component_decomposition.py [--trials 100]
Output: figures/{pdf,png,svg}/supp_component_decomposition.*
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from apl_kc_targeted_inhibition.model.config import SimConfig
from apl_kc_targeted_inhibition.model.simulation import run_one_fly

# Parameter values of configs/default.toml
CR_CS_MINUS = 0.10   # targeted inhibition (KC output gain depression)
LR_CS_MINUS = 0.12   # KC->MBON_approach potentiation

VARIANTS = [
    ("Targeted inhibition", CR_CS_MINUS, 0.0),
    ("Synaptic potentiation", 0.0, LR_CS_MINUS),
]
COLORS = {"Targeted inhibition": "#1b7837", "Synaptic potentiation": "#762a83"}

PARADIGMS = [
    ("DC", "Differential\nConditioning"),
    ("NF", "Feature-Negative\nDiscrimination"),
    ("NP", "Negative\nPatterning"),
    ("PF", "Feature-Positive\nDiscrimination"),
    ("PP", "Positive\nPatterning"),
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
        [{"trial": r.trial, "cycle": r.cycle, "protocol": r.protocol.value, "ip": r.ip} for r in rows]
    )


def delta_ip(df: pd.DataFrame, code: str) -> pd.DataFrame:
    """Per-fly LI_cycle5 - LI_cycle1, for one paradigm.

    Absolute change rather than a percentage: several isolated single-component
    variants (in particular "targeted inhibition only" in Negative Patterning)
    have a cycle-1 baseline close to zero, so normalising by it is numerically
    unstable and would exaggerate an otherwise modest absolute effect. Absolute
    LI units are directly comparable to the boxplots elsewhere in this study
    (e.g. Fig 1c), which use the same scale.
    """
    sub = df[df.protocol == code]
    c1 = sub[sub.cycle == 1].set_index("trial")["ip"]
    c5 = sub[sub.cycle == 5].set_index("trial")["ip"]
    return (c5 - c1).rename("delta_li")


def bootstrap_ci(df: pd.DataFrame, code: str, n_boot: int = 2000, seed: int = 0):
    """Mean and 95% percentile bootstrap CI of mean(LI_cycle5) - mean(LI_cycle1)."""
    sub = df[df.protocol == code]
    c1 = sub[sub.cycle == 1].set_index("trial")["ip"].values
    c5 = sub[sub.cycle == 5].set_index("trial")["ip"].values
    n = len(c1)
    rng = np.random.default_rng(seed)
    boot = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        boot[i] = c5[idx].mean() - c1[idx].mean()
    point = c5.mean() - c1.mean()  # = mean of delta_ip's per-fly values
    lo, hi = np.percentile(boot, [2.5, 97.5])
    return point, lo, hi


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

    # Per-fly delta-LI table for the boxplot, long format.
    rows = []
    for label, _, _ in VARIANTS:
        for code, _ in PARADIGMS:
            for trial, d in delta_ip(results[label], code).items():
                rows.append({"paradigm": code, "component": label, "delta_li": d})
    plot_df = pd.DataFrame(rows)

    fig, (ax_box, ax_forest) = plt.subplots(
        1, 2, figsize=(11.5, 5.2), gridspec_kw={"width_ratios": [2.1, 1]}, sharey=False
    )

    # ---- left: boxplot, one box per paradigm x component ----
    codes = [c for c, _ in PARADIGMS]
    labels = [lbl for _, lbl in PARADIGMS]
    comp_order = [label for label, _, _ in VARIANTS]
    sns.boxplot(
        ax=ax_box, data=plot_df, x="paradigm", y="delta_li", hue="component",
        order=codes, hue_order=comp_order, palette=COLORS,
        fill=False, width=0.55, fliersize=0, linewidth=1.5, gap=0.12,
    )
    ax_box.axhline(0, color="red", ls=":", lw=1.6)
    ax_box.set_xticklabels(labels, fontsize=9)
    ax_box.set_xlabel("")
    ax_box.set_ylabel("Per-fly Δ Learning Index, cycle 1 → cycle 5")
    ax_box.set_title("Distribution across simulated flies (N=100)", fontsize=10)
    ax_box.spines[["top", "right"]].set_visible(False)
    ax_box.legend(title="Component", loc="upper left", fontsize=9, title_fontsize=9, frameon=False)

    # ---- right: forest plot, mean +/- 95% bootstrap CI, same colours ----
    n_comp = len(VARIANTS)
    offsets = (np.arange(n_comp) - (n_comp - 1) / 2) * 0.22
    y_positions = np.arange(len(PARADIGMS))[::-1]  # DC at top, PP at bottom
    for (label, _, _), off in zip(VARIANTS, offsets):
        pts, los, his, ys = [], [], [], []
        for y, (code, _) in zip(y_positions, PARADIGMS):
            pt, lo, hi = bootstrap_ci(results[label], code)
            pts.append(pt); los.append(pt - lo); his.append(hi - pt); ys.append(y + off)
        ax_forest.errorbar(pts, ys, xerr=[los, his], fmt="o", ms=5, lw=1.6, capsize=3,
                            color=COLORS[label], label=label)
    ax_forest.axvline(0, color="red", ls=":", lw=1.6)
    ax_forest.set_yticks(np.arange(len(PARADIGMS))[::-1])
    ax_forest.set_yticklabels([{"NF": "FND", "PF": "FPD"}.get(code, code) for code, _ in PARADIGMS])
    ax_forest.set_ylim(-0.6, len(PARADIGMS) - 0.4)
    ax_forest.set_xlabel("Mean Δ Learning Index,\ncycle 1 → cycle 5")
    ax_forest.set_title("Magnitude of each\ncomponent's contribution", fontsize=10)
    ax_forest.spines[["top", "right"]].set_visible(False)

    fig.tight_layout()

    out = Path(args.out)
    for fmt in ("pdf", "png", "svg"):
        d = out / fmt
        d.mkdir(parents=True, exist_ok=True)
        fig.savefig(d / f"supp_component_decomposition.{fmt}", dpi=300, bbox_inches="tight")

    # numeric summary, for the text
    print(f"\nmean delta LI, cycle1->cycle5 (n={args.trials} simulated flies, connect={args.connect})\n")
    for code, label_p in PARADIGMS:
        print(label_p.replace(chr(10), " "))
        for label, _, _ in VARIANTS:
            pt, lo, hi = bootstrap_ci(results[label], code)
            print(f"   {label:24s} {pt:+7.1f}   95% CI [{lo:+.1f}, {hi:+.1f}]")
        print()


if __name__ == "__main__":
    main()
