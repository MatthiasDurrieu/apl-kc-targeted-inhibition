"""Mushroom Body — PN→KC connectivity matrix and per-odor processing.

Port of MB_process_TwoMBON_New.R.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .config import SimConfig


@dataclass
class MBState:
    """Mutable state of one Mushroom Body across training cycles for one protocol."""

    mbon_app: np.ndarray   # approach MBON weights, shape (n_kc,), init=1
    mbon_av:  np.ndarray   # avoidance MBON weights, shape (n_kc,), init=1
    kc_coef:  np.ndarray   # per-KC synaptic weight (targeted inhibition), init=1
    apl_coef: np.ndarray   # per-KC APL inhibition coefficient, init=1
    papl_cs_plus: float    # current CS+ APL strength (can decay with apl_inhib)

    @classmethod
    def fresh(cls, n_kc: int, papl_cs_plus: float) -> "MBState":
        ones = np.ones(n_kc)
        return cls(
            mbon_app=ones.copy(),
            mbon_av=ones.copy(),
            kc_coef=ones.copy(),
            apl_coef=ones.copy(),
            papl_cs_plus=papl_cs_plus,
        )


@dataclass
class ProcessResult:
    """Output of one MB_Process call."""

    rKC: np.ndarray        # post-plasticity KC activity vector
    mbon_app: np.ndarray
    mbon_av:  np.ndarray
    kc_coef:  np.ndarray
    apl_coef: np.ndarray
    papl_out: float        # APL strength to carry into the next CS+ call


class MushroomBody:
    """Mushroom Body with a fixed random PN→KC connectivity matrix.

    One instance per simulated fly (each fly gets its own random wiring).
    """

    def __init__(self, config: SimConfig, rng: np.random.Generator):
        self.cfg = config
        self.mat_pn_kc: np.ndarray = rng.binomial(
            1, config.connect, size=(config.n_kc, config.n_pn)
        ).astype(np.float32)

    # ── core processing ────────────────────────────────────────────────────────

    def process(
        self,
        od_pn: np.ndarray,
        state: MBState,
        papl: float,
        us: bool,
        # allow per-call overrides for blocked-APL / reversal experiments
        lr_cs_plus:  float | None = None,
        cr_cs_minus: float | None = None,
        cr_cs_plus:  float | None = None,
        lr_cs_minus: float | None = None,
        cr_apl:      float | None = None,
        apl_inhib:   float | None = None,
    ) -> ProcessResult:
        """Single odor presentation through the MB with Hebbian/anti-Hebbian plasticity."""
        cfg = self.cfg
        lr_p    = cfg.lr_cs_plus       if lr_cs_plus  is None else lr_cs_plus
        cr_m    = cfg.cr_cs_minus      if cr_cs_minus is None else cr_cs_minus
        cr_p    = cfg.cr_cs_plus       if cr_cs_plus  is None else cr_cs_plus
        cr_pi   = cfg.cr_cs_plus_inhib  # KcCoef depression when US=True (APL active during CS+)
        lr_m    = cfg.lr_cs_minus      if lr_cs_minus is None else lr_cs_minus
        cr_a    = cfg.cr_apl           if cr_apl      is None else cr_apl
        inhib   = cfg.apl_inhib        if apl_inhib   is None else apl_inhib

        # 1. KC excitation via PN→KC connectivity
        rKC = self.mat_pn_kc @ od_pn  # shape (n_kc,)

        # 2. APL divisive inhibition (per-KC)
        rKC = rKC / (papl * state.apl_coef)

        # 3. Spike thresholding → binary KC activity
        rKC = np.where(rKC >= cfg.spike_threshold, 1.0, 0.0)

        # 4. Synaptic plasticity (copy state arrays to avoid aliasing)
        mbon_app = state.mbon_app.copy()
        mbon_av  = state.mbon_av.copy()
        kc_coef  = state.kc_coef.copy()
        apl_coef = state.apl_coef.copy()
        active   = rKC > 0.0

        if us:
            # CS+: depress approach MBON; potentiate KC weights
            mbon_app -= rKC * lr_p * mbon_app
            kc_coef[active] += kc_coef[active] * cr_p * (1.5 - kc_coef[active])
            if cr_pi > 0.0:  # optional APL-driven depression during CS+ (cr_cs_plus_inhib)
                kc_coef[active] -= kc_coef[active] * cr_pi * kc_coef[active]
            papl_out = papl - inhib
        else:
            # CS−: targeted KC depression + APL_coef growth; then MBON plasticity
            kc_coef[active] -= kc_coef[active] * cr_m * kc_coef[active]
            apl_coef[active] += apl_coef[active] * cr_a
            if cfg.cs_minus_mode == "app_repot":
                # One-MBON re-potentiation: approach MBON recovers / overshoots baseline.
                # Linear asymptotic toward ceiling=1.5 — works from any mbon_app value
                # including 0 (which lr_cs_plus=1.0 drives active KCs to after one cycle).
                mbon_app[active] += lr_m * (1.5 - mbon_app[active])
                # mbon_av stays fixed at 1; test formula (mbon_app − mbon_av) = (mbon_app − 1)
            else:
                # av_mbon (default): depress avoidance MBON for CS−-active KCs
                mbon_av -= rKC * lr_m * mbon_av
            papl_out = papl

        # 5. Scale KC output by trained synaptic weights
        rKC = rKC * kc_coef

        return ProcessResult(rKC, mbon_app, mbon_av, kc_coef, apl_coef, papl_out)

    # ── test (read-only) ───────────────────────────────────────────────────────

    def test(
        self,
        od_pn: np.ndarray,
        state: MBState,
    ) -> float:
        """Evaluate an odor without plasticity and return the choice score.

        Choice = Σ(MBON_app * rKC) − Σ(MBON_av * rKC)
        Positive score → approach bias; negative → avoidance bias.
        """
        cfg = self.cfg
        rKC = self.mat_pn_kc @ od_pn
        rKC = rKC / (cfg.papl_test * state.apl_coef)
        rKC = np.where(rKC >= cfg.spike_threshold, 1.0, 0.0)
        rKC = rKC * state.kc_coef
        if self.cfg.mbon_mode == "one":
            return float(np.sum(state.mbon_app * rKC))
        return float(np.sum((state.mbon_app - state.mbon_av) * rKC))
