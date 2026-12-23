#!/usr/bin/env python
"""Run 5 (fpr_): FP on the literature-based model + reinforcement-driven
restoration of KC firing probability (analogue of the gain model's CS-
re-potentiation).

Base: configs/traditional_model.toml (cr_cs_minus = lr_cs_minus = cr_cs_plus = 0).
CS- rule (unchanged, = FPo-_x): spiking CS- KCs: apl_coef += x * apl_coef.
New CS+ rule (us=True): KCs whose PN drive would cross threshold at baseline
inhibition, drive / (papl * 1.0) >= g * spike_threshold, get
    apl_coef -= y * (apl_coef - floor)
gated by DRIVE (not spiking), so KCs silenced by earlier CS- training recover.
  gate G1: g = 1.0 (odour-responsive at baseline); G2: g = 0.5 (looser).
  floor 1.0 (restore to baseline) or 0.67 (= 1/1.5, overshoot).
Grid: x in {0.05, 0.10}, y in {0.05, 0.1, 0.2, 0.5}, gate, floor -> 32 variants.

Conditions as fp_sweep/fpo_sweep: intact, sil_all/sil_plus/sil_minus with
D1 (P_APL 5.5 in phase) and D2 (P_APL 6, suffix _P6); silencing in a phase
switches off all FP plasticity in that phase (incl. the new CS+ rule).
Dop2R knock-down in APL (APL no longer suppressed by the US during the CS+):
  d2kd (CANONICAL since 2026-12-22, == the former "d2kd_both"): the CS- rule
    also acts on spiking CS+ KCs AND the CS+ restoration rule still applies.
    A receptor knock-down removes the DAN->APL modulation, it does not invert
    the KC rule; reinforcement still acts on KCs independently of APL's D2R.
  d2kd_invert (the former "d2kd", kept for comparison only): CS- rule on
    spiking CS+ KCs REPLACES the restoration rule, i.e. inhibition grows for
    both odours -> FND collapses to LI 0 by cycle 5 (contradicts Fig 5).
  d2kd_both: deprecated alias of the canonical d2kd.
NOTE: fpr_li.csv written before 2026-12-22 has cond "d2kd" = the OLD inverted
rule (and "d2kd_both" = the canonical one); fpr_score.py item 8 reads "d2kd".

Outputs: fpr_li.csv, fpr_active.csv (intact; % KCs above threshold at test
per paradigm/role/cycle; RL roles: CS- = A, CS+ = B).
Run (repo root): uv run python scripts/sweep_apl_mechanism/fpr_sweep.py [n_flies]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fp_sweep  # noqa: E402
from apl_kc_targeted_inhibition.model import simulation  # noqa: E402
from apl_kc_targeted_inhibition.model.config import SimConfig  # noqa: E402
from apl_kc_targeted_inhibition.model.mushroom_body import ProcessResult  # noqa: E402

OUT = Path(__file__).resolve().parent
CFG = "configs/traditional_model.toml"
X = [0.05, 0.10]
Y = [0.05, 0.1, 0.2, 0.5]
GATES = {"G1": 1.0, "G2": 0.5}
FLOORS = [1.0, 0.67]
CONDS = [("intact", 5.5), ("sil_all", 5.5), ("sil_plus", 5.5), ("sil_minus", 5.5),
         ("d2kd", 5.5), ("d2kd_invert", 5.5),
         ("sil_all", 6.0), ("sil_plus", 6.0), ("sil_minus", 6.0)]
TEST_ORDER = fp_sweep.TEST_ORDER


class FPRMB(fp_sweep.FPMB):
    gate = 1.0
    floor = 1.0
    p_sil = 5.5
    both = True       # canonical D2R KD: restoration rule kept (not inverted)

    def process(self, od_pn, state, papl, us, **kw):
        cfg = self.cfg
        lr_p, cr_a, y = cfg.lr_cs_plus, cfg.cr_apl, self.y_plus
        assert cfg.cr_cs_minus == 0 and cfg.lr_cs_minus == 0 and cfg.cr_cs_plus == 0
        sil = self.sil_plus if us else self.sil_minus
        if sil:
            papl = self.p_sil
            cr_a = y = 0.0
        drive = self.mat_pn_kc @ od_pn
        act = drive / (papl * state.apl_coef) >= cfg.spike_threshold
        rKC = act.astype(float)
        mbon_app, mbon_av = state.mbon_app.copy(), state.mbon_av.copy()
        kc_coef, apl_coef = state.kc_coef.copy(), state.apl_coef.copy()
        if us:
            mbon_app -= rKC * lr_p * mbon_app
            if self.d2kd:
                apl_coef[act] += apl_coef[act] * cr_a
            if y > 0 and (not self.d2kd or self.both):
                g = drive / (papl * 1.0) >= self.gate * cfg.spike_threshold
                apl_coef[g] -= y * (apl_coef[g] - self.floor)
        else:
            apl_coef[act] += apl_coef[act] * cr_a
        return ProcessResult(rKC * kc_coef, mbon_app, mbon_av, kc_coef, apl_coef, papl)


def one_fly(t, cfg, y, gate, floor, cond, p_sil):
    holder = {}

    class _MB(FPRMB):
        def __init__(self, config, rng):
            super().__init__(config, rng)
            holder["mb"] = self
    _MB.y_plus, _MB.gate, _MB.floor, _MB.p_sil = y, gate, floor, p_sil
    _MB.sil_plus = cond in ("sil_all", "sil_plus")
    _MB.sil_minus = cond in ("sil_all", "sil_minus")
    _MB.d2kd = cond.startswith("d2kd")
    # canonical KD keeps the CS+ restoration rule; only "d2kd_invert" replaces it
    _MB.both = cond != "d2kd_invert"
    simulation.MushroomBody = _MB
    res = simulation.run_one_fly(t, cfg, seed=t)
    li = [(t, r.cycle, r.protocol.value, r.ip, r.cs_minus_avoidance) for r in res]
    act = []
    if cond == "intact":
        for i, f in enumerate(holder["mb"].log):
            c, k = divmod(i, len(TEST_ORDER))
            act.append((t, c + 1, *TEST_ORDER[k], f))
    return li, act


def variants():
    return [(f"FPr_{x}_{y}_{gn}_{fl}", x, y, g, fl)
            for x in X for y in Y for gn, g in GATES.items() for fl in FLOORS]


def main():
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else None
    base = SimConfig.from_toml(CFG)
    assert base.cr_cs_minus == 0 and base.lr_cs_minus == 0 and base.cr_cs_plus == 0
    assert base.apl_inhib == 0
    lis, acts = [], []
    for name, x, y, g, fl in variants():
        cfg = SimConfig.from_toml(CFG)
        cfg.cr_apl = x
        n = trials or cfg.trials
        for cond, p in CONDS:
            out = Parallel(n_jobs=-1)(delayed(one_fly)(t, cfg, y, g, fl, cond, p)
                                      for t in range(n))
            li = pd.DataFrame([r for o in out for r in o[0]],
                              columns=["fly", "cycle", "paradigm", "LI", "CSm"])
            li.insert(0, "cond", cond + ("" if p == 5.5 else "_P6"))
            li.insert(0, "variant", name)
            lis.append(li)
            if cond == "intact":
                a = pd.DataFrame([r for o in out for r in o[1]],
                                 columns=["fly", "cycle", "paradigm", "role", "frac_active"])
                a = a.groupby(["fly", "cycle", "paradigm", "role"], as_index=False).mean()
                a.insert(0, "variant", name)
                acts.append(a)
        print("done", name, flush=True)
    suf = "" if trials is None else f"_test{trials}"
    li_all = pd.concat(lis)
    li_all.to_csv(OUT / f"fpr_li{suf}.csv", index=False)  # full grid (gitignored)
    # trimmed copy, paper variant only (committed; read by make_supp_mechanism_S7.py)
    li_all[li_all.variant == "FPr_0.1_0.05_G1_1.0"].to_csv(OUT / f"fpr_li{suf}_paper.csv", index=False)
    pd.concat(acts).to_csv(OUT / f"fpr_active{suf}.csv", index=False)


if __name__ == "__main__":
    main()
