#!/usr/bin/env python
"""Re-tune KC sparsity to the literature value, then regenerate everything.

WHY
---
The manuscript aims for the in vivo KC sparsity of ~8.4% reported by Lei et al.
(2013).  That level cannot be reached by tuning the APL divisive term P_APL:
the PN drive of a KC is an *integer* count of co-active inputs, so only the
product (spike_threshold x P_APL) matters and the attainable sparsities at
connect=0.043 are discrete -- 23.7%, 12.6%, 6.0%, 2.6%.  8.8% falls in a gap
(P_APL = 6.0, 6.2 and 6.5 all give byte-identical output).

The PN->KC connection probability, by contrast, shifts the input distribution
continuously and does reach the target:

    connect   PN/KC   elements   compound   mean
    0.043      6.3      5.3%       7.5%     6.0%   <- current
    0.046      6.8      7.1%      10.0%     8.1%   <- recommended
    0.048      7.1      8.6%      12.0%     9.7%

0.046 is the best available compromise between Caron et al. (2013) (~6.5 PN
inputs per KC) and Lei et al. (2013) (~8.4% of KCs active).

Re-tuning does not change any conclusion: at all three values NP is negative
and flat in the traditional model and gradual in the full model, DC/FPD/PP are
solved from the first cycle, and FND is intermediate.  The absolute learning
index rescales (more KCs contribute to the sum), which is why every model
figure has to be regenerated together with the config.

USAGE
-----
    uv run python scripts/retune_kc_sparsity.py --check          # report only
    uv run python scripts/retune_kc_sparsity.py --connect 0.046  # apply + regenerate

After it finishes, copy the refreshed PDFs into the manuscript repo::

    cp figures/pdf/{fig1_modelfirst,suppfig1,suppfig2,suppfig3,suppfig5,suppfig6}.pdf \
       ../Durrieu_APLConfigural_2026/figures/

and update the sparsity figures quoted in the Methods (the script prints them).

NOT handled automatically
-------------------------
figures/svg/fig1_schematic.svg is hand-authored in Inkscape; it carries no
sparsity numbers, so it does not need regenerating for this change.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent

# This repo names model figures fig1c_modelfirst / supp1..supp6; the manuscript
# expects fig1_modelfirst / suppfig1..suppfig6 (and has no suppfig4 -- the old
# supplementary PP/FPD figure was promoted into main Figures 1c and 2e,f).
MANUSCRIPT_FIGURE_MAP = {
    "fig1c_modelfirst.pdf":            "fig1_modelfirst.pdf",
    "supp1.pdf":                       "suppfig1.pdf",
    "supp2.pdf":                       "suppfig2.pdf",
    "supp3.pdf":                       "suppfig3.pdf",
    "supp5.pdf":                       "suppfig5.pdf",
    "supp6.pdf":                       "suppfig6.pdf",
    "supp_component_decomposition.pdf": "supp_component_decomposition.pdf",
}

# Scripts that regenerate stored model output, in dependency order.
DATA_SCRIPTS = [
    "scripts/make_fig1c_data.py",
    "scripts/make_supp1_data.py",
]
# Scripts that render model figures directly from freshly run simulations.
FIGURE_SCRIPTS = [
    "scripts/make_supp5.py",
    "scripts/make_supp6.py",
    "scripts/make_supp_apl_mechanisms.py",
    "scripts/make_fig_rl.py",
    "scripts/run_component_decomposition.py",
    "scripts/run_all_figures.py",
]


def measure_sparsity(connect: float, papl: float = 6.0, thr: float = 1.2,
                     n_flies: int = 200) -> dict:
    """Fraction of KCs active for the elements and for their compound."""
    sys.path.insert(0, str(REPO / "src"))
    from apl_kc_targeted_inhibition.model.config import SimConfig
    from apl_kc_targeted_inhibition.model.mushroom_body import MushroomBody
    from apl_kc_targeted_inhibition.model.odor import OdorGenerator

    cfg = SimConfig(connect=connect, papl_test=papl, spike_threshold=thr)
    elem, comp = [], []
    for t in range(n_flies):
        rng = np.random.default_rng(10_000 + t)
        mb, gen = MushroomBody(cfg, rng), OdorGenerator(cfg, rng)
        a, b, ab = gen.generate_compound()
        for od, acc in ((a, elem), (b, elem), (ab, comp)):
            r = (mb.mat_pn_kc @ od.pn_vector) / papl
            acc.append(float(np.mean(r >= thr)))
    e, c = float(np.mean(elem)), float(np.mean(comp))
    return {
        "elements": e, "compound": c, "mean": (2 * e + c) / 3,
        "kc_elements": e * cfg.n_kc, "kc_compound": c * cfg.n_kc,
        "pn_per_kc": connect * cfg.n_pn,
        "input_cutoff": int(np.ceil(thr * papl)),
    }


def report(connect: float) -> dict:
    s = measure_sparsity(connect)
    print(f"\nconnect = {connect}  ({s['pn_per_kc']:.2f} PN inputs per KC; "
          f"a KC fires on >= {s['input_cutoff']} co-active PN inputs)")
    print(f"  single odours : {s['elements'] * 100:5.2f} %  (~{s['kc_elements']:.0f} KCs)")
    print(f"  compound AB   : {s['compound'] * 100:5.2f} %  (~{s['kc_compound']:.0f} KCs)")
    print(f"  mean          : {s['mean'] * 100:5.2f} %")
    return s


def set_connect(connect: float) -> list[Path]:
    """Rewrite `connect = ...` in every config file. Returns the files changed."""
    changed = []
    targets = sorted((REPO / "configs").glob("*.toml"))
    for path in targets:
        text = path.read_text()
        new = re.sub(r"^connect\s*=\s*[0-9.]+",
                     f"connect = {connect}", text, flags=re.MULTILINE)
        if new != text:
            path.write_text(new)
            changed.append(path)
    return changed


def run(script: str) -> None:
    print(f"\n$ python {script}")
    result = subprocess.run([sys.executable, script], cwd=REPO)
    if result.returncode != 0:
        sys.exit(f"FAILED: {script} (exit {result.returncode}) -- "
                 f"repo is now half-updated; `git checkout -- configs data figures` to reset")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--connect", type=float, default=0.046)
    ap.add_argument("--check", action="store_true",
                    help="report sparsity for the current and proposed values, change nothing")
    args = ap.parse_args()

    current = re.search(r"^connect\s*=\s*([0-9.]+)",
                        (REPO / "configs/default.toml").read_text(),
                        flags=re.MULTILINE).group(1)

    print("=== current ===")
    report(float(current))
    if args.check or float(current) == args.connect:
        print("\n=== proposed ===")
        report(args.connect)
        if args.check:
            print("\n--check: nothing written.")
            return
        if float(current) == args.connect:
            print(f"\nconnect is already {args.connect}; nothing to do.")
            return

    print("\n=== proposed ===")
    stats = report(args.connect)

    changed = set_connect(args.connect)
    print(f"\nupdated connect in {len(changed)} config files:")
    for p in changed:
        print(f"   {p.relative_to(REPO)}")

    for script in DATA_SCRIPTS + FIGURE_SCRIPTS:
        run(script)

    print("\n" + "=" * 70)
    print("Done. Update these numbers in sections/materials_and_methods.tex:")
    print(f"   single odours : {stats['elements'] * 100:.1f} %  (~{stats['kc_elements']:.0f} KCs)")
    print(f"   compound AB   : {stats['compound'] * 100:.1f} %  (~{stats['kc_compound']:.0f} KCs)")
    print(f"   PN inputs/KC  : {stats['pn_per_kc']:.2f}")
    print("\nThen copy the refreshed model figures into the manuscript repo.")
    print("NOTE: this repo and the manuscript use different figure names, so each")
    print("file has to be copied individually (a brace-expansion glob will not work):")
    for src, dst in MANUSCRIPT_FIGURE_MAP.items():
        print(f"   cp figures/pdf/{src:<32} ../Durrieu_APLConfigural_2026/figures/{dst}")


if __name__ == "__main__":
    main()
