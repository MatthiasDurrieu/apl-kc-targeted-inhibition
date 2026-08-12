#!/usr/bin/env python
"""Simulate the model's five conditioning paradigms using real, DoOR-derived
receptor-activity profiles for a chosen odour pair, instead of the random
synthetic odour pairs used for every other model figure in this study.

With the default odour pair (3-Octanol, Benzaldehyde -- the two real odours
used in every behavioural experiment reported here), this reproduces the
manuscript's supplementary Fig S8: it shows that the model (unchanged
architecture and parameters, configs/default.toml) reproduces the same
paradigm-by-paradigm pattern seen with the population of 100 random
synthetic odour pairs when driven instead by the specific real odour pair
actually used behaviourally. 100 simulated flies each draw an independent
PN->KC connectivity matrix, but all share the same fixed odour pair,
mirroring how the real experiments always used the same two odours across
different flies -- only the wiring, not the odour identity, is randomised.

This script is written to be reusable with *any* odour pair available in
data/odors/ (any DoOR-exported CSV with ORs/Response columns), so others can
test whether the model's predictions hold for a different odour pair of
interest:

    uv run python scripts/make_supp8_real_odors.py \\
        --odor-a 1-Octanol.csv --odor-b 4-Methylcyclohexanol.csv

DoOR responses are continuous; each receptor channel is called "active" by
rank (top ~63% of channels by response for each element, top ~69% for the
compound -- the model's own *realised* target sparsity after its normal
normalise+threshold step, see Materials & Methods), not by a raw sign
threshold, which is sensitive to each odour's overall response offset (a
naive response>0 threshold gives a misleading result for Benzaldehyde, whose
DoOR profile is broadly shifted positive across nearly all channels).

Usage:  uv run python scripts/make_supp8_real_odors.py [--odor-a FILE]
        [--odor-b FILE] [--trials 100]
Output (default odour pair): figures/{pdf,png,svg}/supp_real_odors.*
Output (other odour pairs):   figures/{pdf,png,svg}/real_odors_<A>_<B>.*
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from apl_kc_targeted_inhibition.model.config import SimConfig
from apl_kc_targeted_inhibition.model.door import available_door_odors, build_door_odor_patterns
from apl_kc_targeted_inhibition.model.simulation import run_one_fly

ODOR_DIR = Path("data/odors")
DEFAULT_ODOR_A = "3-Octanol.csv"
DEFAULT_ODOR_B = "Benzaldehyde.csv"

PARADIGMS = [
    ("DC", "Differential Conditioning"),
    ("NF", "Feature-Negative Discrimination"),
    ("NP", "Negative Patterning"),
    ("PF", "Feature-Positive Discrimination"),
    ("PP", "Positive Patterning"),
]
COLOR = "#008080"  # teal: deliberately unrelated to every other model figure's
                    # palette (viridis-by-cycle, or S6's gray/green/purple/black
                    # variant colors) -- this isn't a model-variant comparison,
                    # it's a different simulation procedure (one fixed real
                    # odour pair; only PN->KC wiring is randomised across flies).


def run_real_odor_pair(odor_a: str, odor_b: str, trials: int) -> pd.DataFrame:
    cfg = SimConfig.from_toml("configs/default.toml")
    cfg.trials = trials

    path_a, path_b = ODOR_DIR / odor_a, ODOR_DIR / odor_b
    for p, name in [(path_a, odor_a), (path_b, odor_b)]:
        if not p.exists():
            raise SystemExit(
                f"'{name}' not found in {ODOR_DIR}/. Available odours:\n  "
                + "\n  ".join(available_door_odors(ODOR_DIR))
            )
    od_a, od_b, od_ab, gl, diag = build_door_odor_patterns(path_a, path_b, cfg.pn_per_gl)
    cfg.gl = gl  # the real pair's own receptor-channel count, not the 49 synthetic glomeruli

    print(f"{odor_a} vs {odor_b}: {diag['gl']} DoOR receptor channels (union of coverage)")
    print(f"  active fraction (rank-based, target element=0.63, compound=0.69):"
          f"  A={diag['active_frac_a']:.2f}  B={diag['active_frac_b']:.2f}  AB={diag['active_frac_ab']:.2f}")
    print(f"  raw-response correlation (A vs B across channels): {diag['raw_correlation']:.2f}")

    rows = []
    for t in range(cfg.trials):
        rows += run_one_fly(t, cfg, seed=t, fixed_odors=(od_a, od_b, od_ab))
    return pd.DataFrame([{"cycle": r.cycle, "protocol": r.protocol.value, "ip": r.ip}
                          for r in rows if r.protocol.value in {c for c, _ in PARADIGMS}])


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--odor-a", default=DEFAULT_ODOR_A,
                    help=f"DoOR CSV in {ODOR_DIR}/ for the CS+ element (default: {DEFAULT_ODOR_A})")
    ap.add_argument("--odor-b", default=DEFAULT_ODOR_B,
                    help=f"DoOR CSV in {ODOR_DIR}/ for the CS- element (default: {DEFAULT_ODOR_B})")
    ap.add_argument("--trials", type=int, default=100)
    ap.add_argument("--out", default="figures")
    args = ap.parse_args()

    df = run_real_odor_pair(args.odor_a, args.odor_b, args.trials)

    # Same layout as the other model figures (paradigm on x, training cycle as
    # dodged sub-groups, e.g. make_fig1c in figures.py): one shared axis rather
    # than a separate panel per paradigm, so effect sizes are directly
    # comparable across paradigms. Every cycle uses the *same* teal, unlike
    # fig1c's per-cycle viridis palette, since the point here is not to
    # contrast conditions but to show this is a single, fixed odour pair.
    codes = [code for code, _ in PARADIGMS]
    xtick_labels = {"DC": "DC", "NF": "FND", "NP": "NP", "PF": "FPD", "PP": "PP"}
    cycle_order = sorted(df["cycle"].unique())

    fig, ax = plt.subplots(figsize=(10, 5.5))
    sns.boxplot(
        ax=ax, data=df, x="protocol", y="ip", hue="cycle",
        order=codes, hue_order=cycle_order,
        palette=[COLOR] * len(cycle_order), fill=False, width=0.62,
        fliersize=0, linewidth=1.4, gap=0.08,
    )
    ax.axhline(0, color="red", ls=":", lw=1.6)
    ax.set_xticklabels([xtick_labels[c] for c in codes])
    ax.set_xlabel("")
    ax.set_ylabel("Learning Index (LI)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(title="Training\ncycle", loc="center left", bbox_to_anchor=(1.01, 0.5),
              fontsize=9, title_fontsize=9, frameon=False)
    fig.tight_layout()

    is_default = (args.odor_a == DEFAULT_ODOR_A and args.odor_b == DEFAULT_ODOR_B)
    if is_default:
        stem = "supp_real_odors"
    else:
        slug = lambda s: re.sub(r"[^A-Za-z0-9]+", "", Path(s).stem)
        stem = f"real_odors_{slug(args.odor_a)}_{slug(args.odor_b)}"

    out = Path(args.out)
    for fmt in ("pdf", "png", "svg"):
        d = out / fmt
        d.mkdir(parents=True, exist_ok=True)
        fig.savefig(d / f"{stem}.{fmt}", dpi=300, bbox_inches="tight")
    print(f"\nWrote figures/{{pdf,png,svg}}/{stem}.*")

    print(f"\nmean LI per cycle (n={args.trials} simulated flies)\n")
    for code, title in PARADIGMS:
        m = df[df.protocol == code].groupby("cycle").ip.mean()
        chg = (m.iloc[-1] - m.iloc[0]) / abs(m.iloc[0]) * 100 if abs(m.iloc[0]) > 1e-9 else float("nan")
        print(f"  {title:32s} " + " ".join(f"{v:6.1f}" for v in m.values) + f"   c1->c5 {chg:+7.0f}%")


if __name__ == "__main__":
    main()
