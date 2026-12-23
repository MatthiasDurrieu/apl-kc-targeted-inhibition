#!/usr/bin/env python
"""Firing-probability (FP) alternative vs the paper's output-gain model, scored
against a checklist of paper + literature results.

Variants (everything else = configs/default.toml, incl. CS- MBON re-potentiation):
  A        : paper model, cr_cs_minus=0.10, cr_apl=0  (KCs keep firing, output gain drops)
  FPm_x    : cr_cs_minus=0, cr_apl=x  -> CS--active KCs get more APL inhibition
             BEFORE threshold (apl_coef grows) -> less likely to fire
  FPpm_x   : FPm_x + during the CS+ (US suppresses APL) CS+-active KCs get
             apl_coef -= apl_coef*y, y=x, floored at APL_FLOOR -> more likely to fire
  x in {0.02, 0.05, 0.10}

Conditions (per variant), simulated by overriding MushroomBody.process() here
(package untouched):
  intact   : as above
  sil_all  : APL silenced during the whole training (CS+ and CS-)
  sil_plus : APL silenced during CS+ only
  sil_minus: APL silenced during CS- only
  d2kd     : D2R knock-down in APL = APL no longer suppressed by the US during the
             CS+ -> the CS- APL-dependent rules also act on CS+-active KCs
             (A: kc_coef depression; FP: apl_coef growth; FP+-: growth instead of
             the CS+ decrease).  For the gain model A (cr_apl = 0, y = 0) there is
             no APL-dependent CS+ rule to replace, so the canonical knock-down
             "d2kd_both" is numerically identical to "d2kd" (verified by
             d2r_sweep.py, 2026-12-22); cond names starting with "d2kd" are all
             accepted and behave the same here.
"APL silenced" in a phase = divisive inhibition P_APL reduced to P_SIL (5.5, the
paper's Fig S5/S6 convention) AND every APL-dependent KC plasticity off in that
phase (cr_cs_minus, cr_apl, FP+- CS+ decrease) AND the CS- approach-MBON
re-potentiation (lr_cs_minus), which default.toml defines as triggered by APL
re-engagement during the CS-.
Test is always read out with APL intact (papl_test=6) on the trained state.

Outputs (same folder): fp_li.csv (per fly: variant, cond, cycle, paradigm, LI,
CSm = raw choice score of the CS-), fp_active.csv (per fly, intact only: % KCs
above threshold at test for CS+ and CS-).

Run (repo root): uv run python scripts/sweep_apl_mechanism/fp_sweep.py
Silencing definition D2 (P_APL unchanged = 6, only APL-dependent plasticity
blocked), silencing conditions only, -> fp_li_silP6.csv:
     uv run python scripts/sweep_apl_mechanism/fp_sweep.py 6
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from apl_kc_targeted_inhibition.model import simulation
from apl_kc_targeted_inhibition.model.config import SimConfig
from apl_kc_targeted_inhibition.model.mushroom_body import MushroomBody, ProcessResult

OUT = Path(__file__).resolve().parent
X_GRID = [0.02, 0.05, 0.10]
APL_FLOOR = 0.1
P_SIL = float(sys.argv[1]) if len(sys.argv) > 1 else 5.5
CONDS = (["intact", "sil_all", "sil_plus", "sil_minus", "d2kd"] if P_SIL == 5.5
         else ["sil_all", "sil_plus", "sil_minus"])
SUFFIX = "" if P_SIL == 5.5 else f"_silP{P_SIL:g}"

TEST_ORDER = [
    ("DC", "CS+"), ("DC", "CS-"),
    ("NF", "CS+"), ("NF", "CS-"),
    ("NP", "CS+"), ("NP", "CS+"), ("NP", "CS-"),
    ("PF", "CS-"), ("PF", "CS+"),
    ("PP", "CS-"), ("PP", "CS-"), ("PP", "CS+"),
    ("SS", "CS+"), ("SS", "CS-"),
    ("RL", "CS-"), ("RL", "CS+"),
]


class FPMB(MushroomBody):
    """MushroomBody with FP+- CS+ rule, APL silencing and D2-KD switches."""

    y_plus = 0.0          # FP+-: CS+ apl_coef decrease rate
    sil_plus = False
    sil_minus = False
    d2kd = False

    def __init__(self, config, rng):
        super().__init__(config, rng)
        self.log: list[float] = []

    def process(self, od_pn, state, papl, us, **kw):
        cfg = self.cfg
        cr_m, cr_a, lr_p, lr_m = cfg.cr_cs_minus, cfg.cr_apl, cfg.lr_cs_plus, cfg.lr_cs_minus
        y = self.y_plus
        sil = self.sil_plus if us else self.sil_minus
        if sil:
            papl = P_SIL
            cr_m = cr_a = y = lr_m = 0.0
        rKC = self.mat_pn_kc @ od_pn
        rKC = rKC / (papl * state.apl_coef)
        rKC = np.where(rKC >= cfg.spike_threshold, 1.0, 0.0)
        mbon_app, mbon_av = state.mbon_app.copy(), state.mbon_av.copy()
        kc_coef, apl_coef = state.kc_coef.copy(), state.apl_coef.copy()
        act = rKC > 0.0
        if us:
            mbon_app -= rKC * lr_p * mbon_app
            if self.d2kd:   # APL not suppressed -> CS- APL rules also on CS+ KCs
                kc_coef[act] -= kc_coef[act] * cr_m * kc_coef[act]
                apl_coef[act] += apl_coef[act] * cr_a
            elif y > 0:
                apl_coef[act] = np.maximum(apl_coef[act] - apl_coef[act] * y, APL_FLOOR)
        else:
            kc_coef[act] -= kc_coef[act] * cr_m * kc_coef[act]
            apl_coef[act] += apl_coef[act] * cr_a
            assert cfg.cs_minus_mode == "app_repot"
            mbon_app[act] += lr_m * (1.5 - mbon_app[act])
        return ProcessResult(rKC * kc_coef, mbon_app, mbon_av, kc_coef, apl_coef, papl)

    def test(self, od_pn, state):
        drive = self.mat_pn_kc @ od_pn
        self.log.append(float((drive / (self.cfg.papl_test * state.apl_coef)
                               >= self.cfg.spike_threshold).mean()))
        return super().test(od_pn, state)


def one_fly(t, cfg, y, cond):
    holder = {}

    class _MB(FPMB):
        def __init__(self, config, rng):
            super().__init__(config, rng)
            holder["mb"] = self
    _MB.y_plus = y
    _MB.sil_plus = cond in ("sil_all", "sil_plus")
    _MB.sil_minus = cond in ("sil_all", "sil_minus")
    _MB.d2kd = cond.startswith("d2kd")
    simulation.MushroomBody = _MB
    res = simulation.run_one_fly(t, cfg, seed=t)
    li = [(t, r.cycle, r.protocol.value, r.ip, r.cs_minus_avoidance) for r in res]
    act = []
    if cond == "intact":
        log = holder["mb"].log
        for i, f in enumerate(log):
            c, k = divmod(i, len(TEST_ORDER))
            act.append((t, c + 1, *TEST_ORDER[k], f))
    return li, act


def main():
    variants = [("A", 0.10, 0.0, 0.0)]
    for x in X_GRID:
        variants += [(f"FPm_{x}", 0.0, x, 0.0), (f"FPpm_{x}", 0.0, x, x)]
    lis, acts = [], []
    for name, cr_m, cr_a, y in variants:
        cfg = SimConfig.from_toml("configs/default.toml")
        cfg.cr_cs_minus, cfg.cr_apl = cr_m, cr_a
        for cond in CONDS:
            out = Parallel(n_jobs=-1)(delayed(one_fly)(t, cfg, y, cond)
                                      for t in range(cfg.trials))
            li = pd.DataFrame([r for o in out for r in o[0]],
                              columns=["fly", "cycle", "paradigm", "LI", "CSm"])
            li.insert(0, "cond", cond + SUFFIX.replace("_silP", "_P")); li.insert(0, "variant", name)
            lis.append(li)
            if cond == "intact":
                a = pd.DataFrame([r for o in out for r in o[1]],
                                 columns=["fly", "cycle", "paradigm", "role", "frac_active"])
                a = a.groupby(["fly", "cycle", "paradigm", "role"], as_index=False).mean()
                a.insert(0, "variant", name)
                acts.append(a)
            print("done", name, cond, flush=True)
    li_all = pd.concat(lis)
    li_all.to_csv(OUT / f"fp_li{SUFFIX}.csv", index=False)  # full grid (gitignored)
    # trimmed copy, paper model only (committed; read by make_supp_mechanism_S7.py)
    li_all[li_all.variant == "A"].to_csv(OUT / f"fp_li{SUFFIX}_paper.csv", index=False)
    if acts:
        pd.concat(acts).to_csv(OUT / "fp_active.csv", index=False)


if __name__ == "__main__":
    main()
