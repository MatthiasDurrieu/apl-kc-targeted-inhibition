#!/usr/bin/env python
"""FP-only test: literature-based model (configs/traditional_model.toml, Fig 1c
left: cr_cs_minus = 0, lr_cs_minus = 0, cr_cs_plus = 0) + ONLY APL-driven changes
in KC firing probability (per-KC apl_coef, applied before the spike threshold).

Variants (100 flies, seed = fly index, 5 cycles):
  L          : literature-based model alone (x = 0)
  FPo-_x     : CS--active KCs: apl_coef += apl_coef * x (cr_apl = x)
  FPo+-_x_y  : FPo-_x + during the CS+ (APL suppressed by US) CS+-active KCs:
               apl_coef -= apl_coef * y, floor 0.1
Conditions and silencing definitions D1 (P_APL 5.5 in phase) / D2 (P_APL 6) are
those of fp_sweep.py (FPMB/one_fly reused unchanged); since lr_cs_minus = 0 and
cr_cs_minus = 0, silencing only switches off the FP plasticity (+ P_APL in D1).

Outputs: fpo_li.csv (all conds, D2 conds suffixed _P6), fpo_active.csv.
Run (repo root): uv run python scripts/sweep_apl_mechanism/fpo_sweep.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fp_sweep  # noqa: E402
from apl_kc_targeted_inhibition.model.config import SimConfig  # noqa: E402

OUT = Path(__file__).resolve().parent
CFG = "configs/traditional_model.toml"
X_M = [0.01, 0.02, 0.05, 0.10, 0.20, 0.40]
X_PM = [0.02, 0.05, 0.10, 0.20]
Y_PM = [0.01, 0.02, 0.05]
CONDS = [("intact", 5.5), ("sil_all", 5.5), ("sil_plus", 5.5), ("sil_minus", 5.5),
         ("d2kd", 5.5), ("sil_all", 6.0), ("sil_plus", 6.0), ("sil_minus", 6.0)]


def fly(t, cfg, y, cond, p_sil):
    fp_sweep.P_SIL = p_sil          # set inside the worker process
    return fp_sweep.one_fly(t, cfg, y, cond)


def variants():
    v = [("L", 0.0, 0.0)]
    v += [(f"FPo-_{x}", x, 0.0) for x in X_M]
    v += [(f"FPo+-_{x}_{y}", x, y) for x in X_PM for y in Y_PM]
    return v


def main():
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else None
    base = SimConfig.from_toml(CFG)
    assert base.cr_cs_minus == 0 and base.lr_cs_minus == 0 and base.cr_cs_plus == 0
    lis, acts = [], []
    for name, x, y in variants():
        cfg = SimConfig.from_toml(CFG)
        cfg.cr_apl = x
        n = trials or cfg.trials
        for cond, p in CONDS:
            out = Parallel(n_jobs=-1)(delayed(fly)(t, cfg, y, cond, p) for t in range(n))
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
    pd.concat(lis).to_csv(OUT / f"fpo_li{suf}.csv", index=False)
    pd.concat(acts).to_csv(OUT / f"fpo_active{suf}.csv", index=False)


if __name__ == "__main__":
    main()
