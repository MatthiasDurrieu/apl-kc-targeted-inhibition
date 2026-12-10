#!/usr/bin/env python
"""Supplementary Fig S6 — alternative 'two opposing learning traces' model.

Instead of the KC activity modulation of the main model, the CS- here forms a
parallel, opposing (appetitive) memory: CS- presentations depress the KC->avoidance-MBON
synapses (cs_minus_mode="av_mbon", lr_cs_minus), while CS+ depresses the
KC->approach-MBON synapses as usual.  No KC weight modulation (cr_cs_minus = 0).

This alternative also solves NP under normal APL (a), but its predictions under
APL silencing are the OPPOSITE of the behavioural data: inhibiting APL during CS+
harms all tasks (c), whereas inhibiting APL during CS- leaves NP intact (d).
APL silencing = removing sparse coding (PAPL -> 1) during the silenced phase(s);
the test is always read out with APL active (PAPL = 6, no reinforcement at test).

Run:  uv run python scripts/make_supp6.py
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
PROTOS = ["DC", "NF", "NP", "PF", "PP"]
# paper terminology on the x-axis (Feature-Negative/Positive Discrimination)
_XTICK = {"NF": "FND", "PF": "FPD"}

# dual opposing-trace model (no KC modulation)
# lr_cs_minus (opposing-trace rate) calibrated so that, under normal APL (panel a),
# NP is unsolved after 1 cycle and solved after 5 (gradual acquisition).
_DUAL = dict(cs_minus_mode="av_mbon", lr_cs_minus=0.05, cr_cs_minus=0.0,
             cr_cs_plus=0.0, cr_cs_plus_inhib=0.0, lr_cs_plus=1.0,
             spike_threshold=1.2)

# "APL inhibited" = a moderate reduction of divisive inhibition, NOT full removal.
# PAPL=1 saturates the KC code (~91% of KCs active) and destroys pattern
# separation, collapsing even DC; a moderate value (~2x normal density) impairs
# compound discrimination (NP) while leaving the elemental CS+ association intact.
NORMAL_PAPL, INHIB_PAPL, TEST_PAPL = 6.0, 5.5, 6.0

# (title, papl_cs_plus, papl_cs_minus, papl_test)
PANELS = [
    ("a)  Normal APL",                                NORMAL_PAPL, NORMAL_PAPL, TEST_PAPL),
    ("b)  APL inhibited during CS+ & CS−",            INHIB_PAPL,  INHIB_PAPL,  TEST_PAPL),
    ("c)  APL inhibited during CS+ only",             INHIB_PAPL,  NORMAL_PAPL, TEST_PAPL),
    ("d)  APL inhibited during CS− only",             NORMAL_PAPL, INHIB_PAPL,  TEST_PAPL),
]


def run_panel(pp, pm, pt):
    cfg = SimConfig.from_toml("configs/default.toml")
    for k, v in _DUAL.items():
        setattr(cfg, k, v)
    cfg.papl_cs_plus, cfg.papl_cs_minus, cfg.papl_test = pp, pm, pt
    cfg.trials, cfg.n_jobs = TRIALS, -1
    df = results_to_dataframe(run_simulation(cfg))
    df["NbCycles"] = df["NbCycles"].astype(str)
    return df


def main():
    cycles_str = [str(c) for c in range(1, CYCLES + 1)]
    palette = {str(c): tuple(plt.cm.viridis(x))
               for c, x in zip(range(1, CYCLES + 1), np.linspace(0.1, 0.9, CYCLES))}

    print(f"Running 4 panels x {TRIALS} flies ...")
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5), squeeze=False)
    for idx, (title, pp, pm, pt) in enumerate(PANELS):
        ax = axes[idx // 2][idx % 2]
        df = run_panel(pp, pm, pt)
        sub = df[df["Protocol"].isin(PROTOS)]
        med = {p: (sub[(sub.Protocol == p) & (sub.NbCycles == "1")]["IP"].median(),
                   sub[(sub.Protocol == p) & (sub.NbCycles == "5")]["IP"].median())
               for p in PROTOS}
        print(f"  {title[:5]}: " + "  ".join(f"{p}:{v[0]:+.0f}->{v[1]:+.0f}"
                                             for p, v in med.items()))
        sns.boxplot(
            ax=ax, data=sub, x="Protocol", y="IP", hue="NbCycles",
            order=PROTOS, hue_order=cycles_str, palette=palette,
            fill=False, fliersize=0, linewidth=1.1, width=0.66, gap=0.08,
        )
        ax.axhline(0, color="red", lw=1.0, ls=":")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if ax.get_legend() is not None:
            ax.get_legend().remove()
        ax.set_title(title, fontsize=12, fontweight="bold", loc="left")
        ax.set_ylabel("Learning Index (LI)")
        ax.set_xlabel("Protocol")
        ax.set_xticklabels(
            [_XTICK.get(t.get_text(), t.get_text()) for t in ax.get_xticklabels()],
            fontweight="bold")

    handles = [plt.Line2D([0], [0], color=palette[str(c)], lw=2.5, label=str(c))
               for c in range(1, CYCLES + 1)]
    fig.legend(handles=handles, title="Training cycles", loc="center right",
               fontsize=10, title_fontsize=11, frameon=False)
    fig.tight_layout(rect=(0, 0, 0.93, 1.0), h_pad=2.5, w_pad=2.0)

    out = Path("figures")
    for fmt in ("svg", "pdf", "png"):
        (out / fmt).mkdir(parents=True, exist_ok=True)
        fig.savefig(out / fmt / f"supp6.{fmt}", dpi=200, bbox_inches="tight")
    print("Saved -> figures/{svg,pdf,png}/supp6")


if __name__ == "__main__":
    main()
