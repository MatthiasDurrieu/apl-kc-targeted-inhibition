"""Simulation runner: one fly and parallel multi-fly."""

from __future__ import annotations

from typing import Any

import numpy as np

from .config import SimConfig
from .mushroom_body import MushroomBody, MBState
from .odor import OdorGenerator, OdorPattern
from .paradigm import Protocol, TrialResult


def run_one_fly(
    trial_idx: int,
    config: SimConfig,
    seed: int,
    fixed_odors: tuple[OdorPattern, OdorPattern, OdorPattern] | None = None,
) -> list[TrialResult]:
    """Simulate a full training+test session for a single fly.

    Each fly gets independent random odors and a fresh PN→KC connectivity matrix,
    unless `fixed_odors` = (od_a, od_b, od_ab) is given, in which case every fly
    shares that fixed odour identity and only the PN→KC wiring is randomised
    (used to test the model against real, e.g. DoOR-derived, odour
    representations -- see model.door). Protocol SS (a *different*,
    independently-generated "similar pair") has no defined analogue for an
    arbitrary named odour pair and is skipped when fixed_odors is given.
    All other protocols are simulated in parallel (separate state per protocol).
    """
    rng = np.random.default_rng(seed)
    mb  = MushroomBody(config, rng)

    if fixed_odors is not None:
        od_a, od_b, od_ab = fixed_odors
        od_c1, od_c2 = None, None
    else:
        gen = OdorGenerator(config, rng)
        od_a, od_b, od_ab = gen.generate_compound()
        od_c1, od_c2       = gen.generate_similar_pair()

    # Fresh independent state per protocol
    states: dict[Protocol, MBState] = {
        p: MBState.fresh(config.n_kc, config.papl_cs_plus)
        for p in Protocol
    }

    results: list[TrialResult] = []

    # ── RL: pre-train with DC (A+/B−) for `cycles` cycles, then record reversal ──
    rl_dc_state = MBState.fresh(config.n_kc, config.papl_cs_plus)
    for _ in range(config.cycles):
        r_a = mb.process(od_a.pn_vector, rl_dc_state, config.papl_cs_plus, us=True)
        r_b = mb.process(od_b.pn_vector, _from(r_a),  config.papl_cs_minus, us=False)
        rl_dc_state = MBState(r_b.mbon_app, r_b.mbon_av, r_b.kc_coef, r_b.apl_coef, r_a.papl_out)
    states[Protocol.RL] = rl_dc_state

    for c in range(1, config.cycles + 1):

        # ── DC (A+ / B−) ──────────────────────────────────────────────────────
        s = states[Protocol.DC]
        r_a  = mb.process(od_a.pn_vector,  s,    config.papl_cs_plus,  us=True)
        r_b  = mb.process(od_b.pn_vector,  _from(r_a), config.papl_cs_minus, us=False)
        states[Protocol.DC] = MBState(r_b.mbon_app, r_b.mbon_av, r_b.kc_coef, r_b.apl_coef, r_a.papl_out)

        s2 = states[Protocol.DC]
        ch_a  = mb.test(od_a.pn_vector,  s2)
        ch_b  = mb.test(od_b.pn_vector,  s2)
        results.append(TrialResult(trial_idx, c, Protocol.DC, ch_b - ch_a, ch_b))

        # ── NF (A+ / AB−) ─────────────────────────────────────────────────────
        s = states[Protocol.NF]
        r_a  = mb.process(od_a.pn_vector,  s,    config.papl_cs_plus,  us=True)
        r_ab = mb.process(od_ab.pn_vector, _from(r_a), config.papl_cs_minus, us=False)
        states[Protocol.NF] = MBState(r_ab.mbon_app, r_ab.mbon_av, r_ab.kc_coef, r_ab.apl_coef, r_a.papl_out)

        s2 = states[Protocol.NF]
        ch_a  = mb.test(od_a.pn_vector,  s2)
        ch_ab = mb.test(od_ab.pn_vector, s2)
        results.append(TrialResult(trial_idx, c, Protocol.NF, ch_ab - ch_a, ch_ab))

        # ── NP (A+ / B+ / AB−) ────────────────────────────────────────────────
        s = states[Protocol.NP]
        r_a  = mb.process(od_a.pn_vector,  s,             s.papl_cs_plus, us=True)
        r_b  = mb.process(od_b.pn_vector,  _from(r_a),   r_a.papl_out,   us=True)
        r_ab = mb.process(od_ab.pn_vector, _from(r_b),   config.papl_cs_minus, us=False)
        states[Protocol.NP] = MBState(r_ab.mbon_app, r_ab.mbon_av, r_ab.kc_coef, r_ab.apl_coef, r_b.papl_out)

        s2 = states[Protocol.NP]
        ch_a  = mb.test(od_a.pn_vector,  s2)
        ch_b  = mb.test(od_b.pn_vector,  s2)
        ch_ab = mb.test(od_ab.pn_vector, s2)
        ip_np = ((ch_ab - ch_a) + (ch_ab - ch_b)) / 2
        results.append(TrialResult(trial_idx, c, Protocol.NP, ip_np, ch_ab))

        # ── PF (AB+ / A−) ─────────────────────────────────────────────────────
        s = states[Protocol.PF]
        r_ab = mb.process(od_ab.pn_vector, s,    config.papl_cs_plus,  us=True)
        r_a  = mb.process(od_a.pn_vector,  _from(r_ab), config.papl_cs_minus, us=False)
        states[Protocol.PF] = MBState(r_a.mbon_app, r_a.mbon_av, r_a.kc_coef, r_a.apl_coef, r_ab.papl_out)

        s2 = states[Protocol.PF]
        ch_a  = mb.test(od_a.pn_vector,  s2)
        ch_ab = mb.test(od_ab.pn_vector, s2)
        results.append(TrialResult(trial_idx, c, Protocol.PF, ch_a - ch_ab, ch_a))

        # ── PP (AB+ / A− / B−) ────────────────────────────────────────────────
        s = states[Protocol.PP]
        r_ab = mb.process(od_ab.pn_vector, s,    config.papl_cs_plus,  us=True)
        r_a  = mb.process(od_a.pn_vector,  _from(r_ab), config.papl_cs_minus, us=False)
        r_b  = mb.process(od_b.pn_vector,  _from(r_a),  config.papl_cs_minus, us=False)
        states[Protocol.PP] = MBState(r_b.mbon_app, r_b.mbon_av, r_b.kc_coef, r_b.apl_coef, r_ab.papl_out)

        s2 = states[Protocol.PP]
        ch_a  = mb.test(od_a.pn_vector,  s2)
        ch_b  = mb.test(od_b.pn_vector,  s2)
        ch_ab = mb.test(od_ab.pn_vector, s2)
        ip_pp = ((ch_a - ch_ab) + (ch_b - ch_ab)) / 2
        results.append(TrialResult(trial_idx, c, Protocol.PP, ip_pp, (ch_a + ch_b) / 2))

        # ── SS (C1+ / C2−) ──── skipped for a fixed odour pair (see docstring)
        if od_c1 is not None:
            s = states[Protocol.SS]
            r_c1 = mb.process(od_c1.pn_vector, s,    config.papl_cs_plus,  us=True)
            r_c2 = mb.process(od_c2.pn_vector, _from(r_c1), config.papl_cs_minus, us=False)
            states[Protocol.SS] = MBState(r_c2.mbon_app, r_c2.mbon_av, r_c2.kc_coef, r_c2.apl_coef, r_c1.papl_out)

            s2 = states[Protocol.SS]
            ch_c1 = mb.test(od_c1.pn_vector, s2)
            ch_c2 = mb.test(od_c2.pn_vector, s2)
            results.append(TrialResult(trial_idx, c, Protocol.SS, ch_c2 - ch_c1, ch_c2))

        # ── RL (B+ / A−) — reversal cycles after DC pre-training ─────────────
        s = states[Protocol.RL]
        r_b  = mb.process(od_b.pn_vector, s,           config.papl_cs_plus,  us=True)
        r_a  = mb.process(od_a.pn_vector, _from(r_b),  config.papl_cs_minus, us=False)
        states[Protocol.RL] = MBState(r_a.mbon_app, r_a.mbon_av, r_a.kc_coef, r_a.apl_coef, r_b.papl_out)

        s2 = states[Protocol.RL]
        ch_a = mb.test(od_a.pn_vector, s2)
        ch_b = mb.test(od_b.pn_vector, s2)
        results.append(TrialResult(trial_idx, c, Protocol.RL, ch_a - ch_b, ch_a))

    return results


def run_simulation(
    config: SimConfig,
    fixed_odors: tuple[OdorPattern, OdorPattern, OdorPattern] | None = None,
) -> "list[TrialResult]":
    """Run all trials in parallel and return the flat list of TrialResult records."""
    from joblib import Parallel, delayed

    all_batches: list[list[TrialResult]] = Parallel(n_jobs=config.n_jobs)(
        delayed(run_one_fly)(t, config, seed=t, fixed_odors=fixed_odors)
        for t in range(config.trials)
    )
    return [r for batch in all_batches for r in batch]


# ── private helper ─────────────────────────────────────────────────────────────

def _from(result: Any) -> MBState:
    """Build an MBState from a ProcessResult (thread-local, no copy needed)."""
    return MBState(
        mbon_app=result.mbon_app,
        mbon_av=result.mbon_av,
        kc_coef=result.kc_coef,
        apl_coef=result.apl_coef,
        papl_cs_plus=result.papl_out,
    )
