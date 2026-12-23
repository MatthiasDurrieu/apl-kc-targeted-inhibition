#!/usr/bin/env python
"""Dop2R knock-down (canonical vs inverted, partial) and APL over-activation,
for the two Supp v2 models.

Models (same 100 flies / seeds / 5 cycles as fp_sweep, fpr_sweep, kcset_sweep):
  gain = "A" = KC gain modulation      : configs/default.toml, cr_cs_minus 0.10,
         cr_apl 0, lr_cs_minus 0.12, fp_sweep.FPMB with y = 0
  fp   = "FPr_0.1_0.05_G1_1.0" = KC firing probability modulation :
         configs/traditional_model.toml, cr_apl 0.10, fpr_sweep.FPRMB
         y = 0.05, gate 1.0, floor 1.0

Dop2R KD = the US (DAN) no longer suppresses APL during the CS+, so the
APL-dependent CS- KC rule also acts on CS+-active KCs:
  gain : kc_coef[act] -= kc_coef[act] * cr_cs_minus * (1-k) * kc_coef[act]
  fp   : apl_coef[act] += apl_coef[act] * cr_apl * (1-k)
with the CS+ rules (mbon_app depression; fp: drive-gated restoration) KEPT
("d2kd_both" = canonical).  "d2kd_invert" (fp only, the former "d2kd") instead
REPLACES the restoration rule by the CS- rule -- a knock-down that inverts the
modulation; kept only for comparison.  For the gain model there is no
APL-dependent CS+ rule, so canonical == invert (asserted below).

Partial KD: k = fraction of DAN->APL suppression REMAINING.
  k = 1 -> intact (no CS- rule during CS+); k = 0 -> full KD.
  The CS+-applied CS- rule is scaled by (1-k); the CS+ rules are never scaled.

APL over-activation, two knobs:
  knob "papl": global APL strength x m (papl_cs_plus, papl_cs_minus, papl_test
    all x m).  This is the exact mirror of the paper's APL-silencing convention
    (P_APL 6 -> 5.5, i.e. m = 0.917), so m > 1 = APL over-activated.
    m in {1, 1.05, 1.1, 1.15, 1.2, 1.3, 1.5, 2} -- above ~1.5 the MB is dark
    (KC drive is a count of PN inputs, so % active steps: 7.7, 7.7, 7.7, 3.5,
    3.5, 1.5, 0.5, 0.01 % for a naive fly), m = 2 kept as the dark endpoint.
  knob "rate": APL-dependent KC plasticity rate x r (gain: cr_cs_minus,
    fp: cr_apl), papl unchanged -- "more APL engagement during the CS-" without
    changing baseline sparseness.  r in {1, 2, 3, 5, 10}.  lr_cs_minus
    (approach-MBON re-potentiation) is NOT scaled.

Outputs (per fly, all paradigms, plus median summaries):
  part kd      -> d2kd_li.csv, d2kd_active.csv, d2kd_summary.csv
  part partial -> partialkd_li.csv, partialkd_summary.csv
  part over    -> aplover_li.csv, aplover_active.csv, aplover_summary.csv
Run (repo root): uv run --with scipy --with pandas python \
  scripts/sweep_apl_mechanism/d2r_sweep.py [kd|partial|over|all]
"""
from __future__ import annotations

import sys
from pathlib import Path

# fp_sweep reads sys.argv[1] as P_SIL at import time -> take our arg away first
_WHAT = sys.argv[1] if len(sys.argv) > 1 else "all"
sys.argv = sys.argv[:1]

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fp_sweep  # noqa: E402
import fpr_sweep  # noqa: E402
from apl_kc_targeted_inhibition.model import simulation  # noqa: E402
from apl_kc_targeted_inhibition.model.config import SimConfig  # noqa: E402
from apl_kc_targeted_inhibition.model.mushroom_body import ProcessResult  # noqa: E402

OUT = Path(__file__).resolve().parent
TO = fp_sweep.TEST_ORDER
N_FLIES = 100
MODELS = ("gain", "fp")
K_GRID = [1.0, 0.75, 0.5, 0.25, 0.0]
M_GRID = [1.0, 1.05, 1.1, 1.15, 1.2, 1.3, 1.5, 2.0]
R_GRID = [1, 2, 3, 5, 10]


def base_cfg(model: str, m: float = 1.0, r: float = 1.0) -> SimConfig:
    if model == "gain":
        cfg = SimConfig.from_toml("configs/default.toml")
        assert cfg.cr_cs_minus == 0.10 and cfg.lr_cs_minus == 0.12
        cfg.cr_apl = 0.0
        cfg.cr_cs_minus *= r
    else:
        cfg = SimConfig.from_toml(fpr_sweep.CFG)
        assert cfg.cr_cs_minus == 0 and cfg.lr_cs_minus == 0 and cfg.cr_cs_plus == 0
        cfg.cr_apl = 0.10 * r
    assert cfg.apl_inhib == 0
    cfg.papl_cs_plus *= m
    cfg.papl_cs_minus *= m
    cfg.papl_test *= m
    return cfg


class GainMB(fp_sweep.FPMB):
    """Gain model with a scalable (partial) D2R knock-down."""

    k = 0.0          # fraction of DAN->APL suppression remaining

    def process(self, od_pn, state, papl, us, **kw):
        cfg = self.cfg
        assert cfg.cr_apl == 0 and self.y_plus == 0
        rKC = self.mat_pn_kc @ od_pn
        act = rKC / (papl * state.apl_coef) >= cfg.spike_threshold
        rKC = act.astype(float)
        mbon_app, mbon_av = state.mbon_app.copy(), state.mbon_av.copy()
        kc_coef, apl_coef = state.kc_coef.copy(), state.apl_coef.copy()
        if us:
            mbon_app -= rKC * cfg.lr_cs_plus * mbon_app
            if self.d2kd:
                cm = cfg.cr_cs_minus * (1.0 - self.k)
                kc_coef[act] -= kc_coef[act] * cm * kc_coef[act]
        else:
            kc_coef[act] -= kc_coef[act] * cfg.cr_cs_minus * kc_coef[act]
            assert cfg.cs_minus_mode == "app_repot"
            mbon_app[act] += cfg.lr_cs_minus * (1.5 - mbon_app[act])
        return ProcessResult(rKC * kc_coef, mbon_app, mbon_av, kc_coef, apl_coef, papl)


class FprMB(fpr_sweep.FPRMB):
    """FP model with a scalable (partial) D2R knock-down."""

    k = 0.0
    invert = False

    def process(self, od_pn, state, papl, us, **kw):
        cfg = self.cfg
        y = self.y_plus
        assert cfg.cr_cs_minus == 0 and cfg.lr_cs_minus == 0 and cfg.cr_cs_plus == 0
        drive = self.mat_pn_kc @ od_pn
        act = drive / (papl * state.apl_coef) >= cfg.spike_threshold
        rKC = act.astype(float)
        mbon_app, mbon_av = state.mbon_app.copy(), state.mbon_av.copy()
        kc_coef, apl_coef = state.kc_coef.copy(), state.apl_coef.copy()
        if us:
            mbon_app -= rKC * cfg.lr_cs_plus * mbon_app
            if self.d2kd:
                apl_coef[act] += apl_coef[act] * cfg.cr_apl * (1.0 - self.k)
            if y > 0 and not (self.d2kd and self.invert):
                g = drive / (papl * 1.0) >= self.gate * cfg.spike_threshold
                apl_coef[g] -= y * (apl_coef[g] - self.floor)
        else:
            apl_coef[act] += apl_coef[act] * cfg.cr_apl
        return ProcessResult(rKC * kc_coef, mbon_app, mbon_av, kc_coef, apl_coef, papl)


def one_fly(t, model, cfg, cond, k):
    holder = {}
    base = GainMB if model == "gain" else FprMB

    class _MB(base):
        def __init__(self, config, rng):
            super().__init__(config, rng)
            holder["mb"] = self
    _MB.sil_plus = _MB.sil_minus = False
    _MB.d2kd = cond.startswith("d2kd")
    _MB.k = k
    if model == "gain":
        _MB.y_plus = 0.0
    else:
        _MB.y_plus, _MB.gate, _MB.floor = 0.05, 1.0, 1.0
        _MB.invert = cond == "d2kd_invert"
        _MB.both = not _MB.invert
    simulation.MushroomBody = _MB
    res = simulation.run_one_fly(t, cfg, seed=t)
    li = [(t, r.cycle, r.protocol.value, r.ip, r.cs_minus_avoidance) for r in res]
    act = [(t, i // len(TO) + 1, *TO[i % len(TO)], f)
           for i, f in enumerate(holder["mb"].log)]
    return li, act


def run(model, cfg, cond, k, tag):
    out = Parallel(n_jobs=-1)(delayed(one_fly)(t, model, cfg, cond, k)
                              for t in range(N_FLIES))
    li = pd.DataFrame([r for o in out for r in o[0]],
                      columns=["fly", "cycle", "paradigm", "LI", "CSm"])
    act = pd.DataFrame([r for o in out for r in o[1]],
                       columns=["fly", "cycle", "paradigm", "role", "frac_active"])
    act = act.groupby(["fly", "cycle", "paradigm", "role"], as_index=False).mean()
    for d in (li, act):
        for key, val in reversed(list(tag.items())):
            d.insert(0, key, val)
    print("done", model, cond, tag, flush=True)
    return li, act


def summarise(li, act, keys):
    s = (li.groupby(keys + ["paradigm", "cycle"])["LI"]
           .agg(median="median", q1=lambda v: v.quantile(.25),
                q3=lambda v: v.quantile(.75), mean="mean",
                frac_zero=lambda v: float((v == 0).mean()))
           .reset_index())
    if act is not None:
        a = (act.groupby(keys + ["cycle", "role"])["frac_active"].mean()
                .mul(100).unstack("role").reset_index()
                .rename(columns={"CS+": "pct_active_CSplus", "CS-": "pct_active_CSminus"}))
        s = s.merge(a, on=keys + ["cycle"], how="left")
    return s


# ── part 1+2: canonical vs inverted KD, LI and % active ──────────────────────
def part_kd():
    lis, acts = [], []
    for model in MODELS:
        cfg = base_cfg(model)
        for cond in ("intact", "d2kd_both", "d2kd_invert"):
            li, act = run(model, cfg, cond, 0.0, {"model": model, "cond": cond})
            lis.append(li)
            acts.append(act)
    li = pd.concat(lis)
    act = pd.concat(acts)
    li.to_csv(OUT / "d2kd_li.csv", index=False)
    act.to_csv(OUT / "d2kd_active.csv", index=False)
    summarise(li, act, ["model", "cond"]).to_csv(OUT / "d2kd_summary.csv", index=False)
    # gain model: canonical == inverted (no APL-dependent CS+ rule to replace)
    g = li[li.model == "gain"]
    a = g[g.cond == "d2kd_both"].LI.to_numpy()
    b = g[g.cond == "d2kd_invert"].LI.to_numpy()
    assert np.allclose(a, b), "gain d2kd_both != d2kd_invert"
    print("check OK: gain d2kd_both == d2kd_invert", flush=True)


# ── part 3: partial knock-down ───────────────────────────────────────────────
def part_partial():
    lis = []
    for model in MODELS:
        cfg = base_cfg(model)
        for k in K_GRID:
            li, _ = run(model, cfg, "d2kd_both", k, {"model": model, "k": k})
            lis.append(li)
    li = pd.concat(lis)
    li.to_csv(OUT / "partialkd_li.csv", index=False)
    summarise(li, None, ["model", "k"]).to_csv(OUT / "partialkd_summary.csv", index=False)


# ── part 4: APL over-activation ──────────────────────────────────────────────
def part_over():
    lis, acts = [], []
    for model in MODELS:
        for m in M_GRID:
            li, act = run(model, base_cfg(model, m=m), "intact", 0.0,
                          {"model": model, "knob": "papl", "level": m})
            lis.append(li)
            acts.append(act)
        for r in R_GRID:
            li, act = run(model, base_cfg(model, r=r), "intact", 0.0,
                          {"model": model, "knob": "rate", "level": float(r)})
            lis.append(li)
            acts.append(act)
    li = pd.concat(lis)
    act = pd.concat(acts)
    li.to_csv(OUT / "aplover_li.csv", index=False)
    act.to_csv(OUT / "aplover_active.csv", index=False)
    summarise(li, act, ["model", "knob", "level"]).to_csv(OUT / "aplover_summary.csv",
                                                          index=False)


def main():
    what = _WHAT
    if what in ("kd", "all"):
        part_kd()
    if what in ("partial", "all"):
        part_partial()
    if what in ("over", "all"):
        part_over()


if __name__ == "__main__":
    main()
