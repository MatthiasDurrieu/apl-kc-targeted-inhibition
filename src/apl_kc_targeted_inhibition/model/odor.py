"""Odor representation and generation (port of CompoundGen.r and OdorSimulator.r)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .config import SimConfig


@dataclass
class OdorPattern:
    """Binary activation pattern for one odor at GL and PN levels."""

    gl_vector: np.ndarray   # binary, shape (gl,)
    pn_vector: np.ndarray   # binary, shape (gl * pn_per_gl,)
    name: str = ""


class OdorGenerator:
    """Generates synthetic odor patterns matching the R model's stochastic logic."""

    def __init__(self, config: SimConfig, rng: np.random.Generator):
        self.cfg = config
        self.rng = rng

    # ── helpers ────────────────────────────────────────────────────────────────

    def _expand_to_pn(self, gl: np.ndarray) -> np.ndarray:
        return np.repeat(gl, self.cfg.pn_per_gl)

    def _make_gl_raw(self) -> np.ndarray:
        """Continuous-valued GL activation before normalisation (CompoundGen step 1)."""
        cfg = self.cfg
        t = cfg.compound_spike_t
        mask = self.rng.binomial(1, cfg.n_gl, size=cfg.gl).astype(bool)
        raw = np.where(
            mask,
            self.rng.uniform(t, 1.0, size=cfg.gl),
            self.rng.uniform(0.0, t,   size=cfg.gl),
        )
        return raw

    # ── public API ─────────────────────────────────────────────────────────────

    def generate_compound(self) -> tuple[OdorPattern, OdorPattern, OdorPattern]:
        """Generate odors A, B, and their compound AB (port of CompoundGen.r)."""
        cfg = self.cfg

        od1_raw = self._make_gl_raw()
        od2_raw = self._make_gl_raw()
        combo_raw = od1_raw + od2_raw

        od1_norm  = od1_raw  / od1_raw.sum()
        od2_norm  = od2_raw  / od2_raw.sum()
        combo_norm = combo_raw / combo_raw.sum()

        mean_sum = np.mean([od1_raw.sum(), od2_raw.sum(), combo_raw.sum()])
        spike_t_norm = 1.5 * (cfg.compound_spike_t / mean_sum)

        od_a  = (od1_norm   > spike_t_norm).astype(float)
        od_b  = (od2_norm   > spike_t_norm).astype(float)
        od_ab = (combo_norm > spike_t_norm).astype(float)

        return (
            OdorPattern(od_a,  self._expand_to_pn(od_a),  "A"),
            OdorPattern(od_b,  self._expand_to_pn(od_b),  "B"),
            OdorPattern(od_ab, self._expand_to_pn(od_ab), "AB"),
        )

    def generate_similar_pair(self) -> tuple[OdorPattern, OdorPattern]:
        """Generate two odors with controlled similarity (port of OdorSimulator.r).

        Pa (config) sets P(GL active in OD2 | GL active in OD1).
        Higher Pa → more overlap between the two odors.
        """
        cfg = self.cfg
        pa = cfg.pa

        od1_gl = self.rng.binomial(1, cfg.n_gl, size=cfg.gl).astype(float)

        # Expected overlap
        gla = od1_gl.sum() * pa
        # Total GL activated by OD2 (independent draw)
        gl_od2_count = self.rng.binomial(cfg.gl, cfg.n_gl)
        reste = gl_od2_count - gla
        n_inactive = int((od1_gl == 0).sum())
        pcomp = float(np.clip(reste / n_inactive, 0.0, 1.0)) if n_inactive > 0 else 0.0

        od2_gl = np.zeros(cfg.gl)
        active_mask = od1_gl == 1
        # For GL shared with OD1: activate with prob pa
        n_shared = int(active_mask.sum())
        od2_gl[active_mask] = self.rng.binomial(1, pa, size=n_shared).astype(float)
        # For GL not in OD1: activate with prob pcomp
        od2_gl[~active_mask] = self.rng.binomial(1, pcomp, size=n_inactive).astype(float)

        return (
            OdorPattern(od1_gl, self._expand_to_pn(od1_gl), "C1"),
            OdorPattern(od2_gl, self._expand_to_pn(od2_gl), "C2"),
        )
