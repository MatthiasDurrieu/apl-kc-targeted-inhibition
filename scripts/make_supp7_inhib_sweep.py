#!/usr/bin/env python
"""Supplementary Fig S7 — is the alternative model's refutation knife-edge?

Fig S5 (make_supp6.py) refutes the "two opposing learning traces" alternative
model using INHIB_PAPL = 5.5 for "APL inhibited". That value was chosen by
hand (P_APL = 1 collapses even DC; see make_supp6.py's comment) and differs
from how APL silencing is implemented everywhere else in the paper (a
plasticity-rule switch, not a change in the divisive term) — see B5 in the
2026-08-11 review. This script sweeps INHIB_PAPL to show that the qualitative
asymmetry the Discussion relies on (APL inhibition during CS+ harms every
paradigm; inhibition during CS- spares NP) holds across a wide range of
inhibition strengths, and 5.5 is not a fragile, cherry-picked point.

Two panels, one line per paradigm (DC, NF, NP):
  left  = "APL inhibited during CS+ only"  (Fig S5 panel c)
  right = "APL inhibited during CS- only"  (Fig S5 panel d)
x-axis = INHIB_PAPL swept from 1.0 (full removal) to 6.0 (no inhibition,
identical to the normal-APL panel a). A vertical line marks 5.5, the value
used in Fig S5.

Run:  uv run python scripts/make_supp7_inhib_sweep.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from apl_kc_targeted_inhibition.model import (
    SimConfig, run_simulation, results_to_dataframe,
)

TRIALS = 150
PROTOS = ["DC", "NF", "NP"]
_XTICK = {"NF": "FND"}
NORMAL_PAPL, TEST_PAPL = 6.0, 6.0
USED_VALUE = 5.5
INHIB_VALUES = np.round(np.arange(1.0, 6.01, 0.5), 2)

# Same "two opposing learning traces" alternative model as make_supp6.py.
_DUAL = dict(cs_minus_mode="av_mbon", lr_cs_minus=0.05, cr_cs_minus=0.0,
             cr_cs_plus=0.0, cr_cs_plus_inhib=0.0, lr_cs_plus=1.0,
             spike_threshold=1.2)

PANELS = [
    ("APL inhibited during CS+ only", "papl_cs_plus"),
    ("APL inhibited during CS− only", "papl_cs_minus"),
]


def run_point(inhib_field: str, inhib_value: float) -> dict:
    cfg = SimConfig.from_toml("configs/default.toml")
    for k, v in _DUAL.items():
        setattr(cfg, k, v)
    cfg.papl_cs_plus = cfg.papl_cs_minus = NORMAL_PAPL
    setattr(cfg, inhib_field, inhib_value)
    cfg.papl_test = TEST_PAPL
    cfg.trials, cfg.n_jobs = TRIALS, -1
    df = results_to_dataframe(run_simulation(cfg))
    return {p: df[(df.Protocol == p) & (df.NbCycles == 5)]["IP"].median()
            for p in PROTOS}


def main():
    palette = {"DC": "#4477AA", "NF": "#CCBB44", "NP": "#EE6677"}

    print(f"Running {len(PANELS)} panels x {len(INHIB_VALUES)} INHIB values "
          f"x {TRIALS} flies ...")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    for ax, (title, field) in zip(axes, PANELS):
        curves = {p: [] for p in PROTOS}
        for inhib in INHIB_VALUES:
            meds = run_point(field, inhib)
            for p in PROTOS:
                curves[p].append(meds[p])
        print(f"  {title}: " + "  ".join(
            f"{p}@5.5={curves[p][list(INHIB_VALUES).index(5.5)]:+.0f}" for p in PROTOS))
        for p in PROTOS:
            ax.plot(INHIB_VALUES, curves[p], marker="o", ms=4, lw=1.6,
                    color=palette[p], label=_XTICK.get(p, p))
        ax.axvline(USED_VALUE, color="grey", ls="--", lw=1.2)
        ax.axhline(0, color="red", lw=0.8, ls=":")
        ax.annotate("5.5 (used in Fig. S4)", xy=(USED_VALUE, 1.0), xycoords=("data", "axes fraction"),
                    xytext=(3, -3), textcoords="offset points",
                    fontsize=8, color="grey", va="top", ha="left")
        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axes[0].set_ylabel("Learning Index (LI) at cycle 5")
    axes[0].legend(frameon=False, fontsize=9, loc="upper left")
    fig.supxlabel("APL activity during inhibition  (1 = full removal, 6 = normal, no inhibition)", fontsize=10)
    fig.tight_layout(rect=(0, 0.03, 1, 1))

    out = Path("figures")
    for fmt in ("svg", "pdf", "png"):
        (out / fmt).mkdir(parents=True, exist_ok=True)
        fig.savefig(out / fmt / f"supp7_cb.{fmt}", dpi=200, bbox_inches="tight")
    print("Saved -> figures/{svg,pdf,png}/supp7")


if __name__ == "__main__":
    main()
