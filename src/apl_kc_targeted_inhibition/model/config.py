"""SimConfig — typed parameter container loaded from a TOML file in ``configs/``.

The dataclass defaults below mirror ``configs/default.toml``, i.e. the
configuration that produced every model figure in the manuscript, so that a bare
``SimConfig()`` and ``SimConfig.from_toml("configs/default.toml")`` agree.
"""

from __future__ import annotations

import tomllib
from dataclasses import dataclass, fields
from pathlib import Path


@dataclass
class SimConfig:
    # Glomeruli / PN
    gl: int = 49
    pn_per_gl: int = 3
    n_gl: float = 0.69
    compound_spike_t: float = 0.40

    # SS odor
    pa: float = 0.8
    ss_odor_mode: str = "synthetic"

    # Mushroom Body
    n_kc: int = 2000
    connect: float = 0.046

    # APL
    papl_test: float = 6.0
    papl_cs_minus: float = 6.0
    papl_cs_plus: float = 6.0
    spike_threshold: float = 1.2
    apl_inhib: float = 0.0
    cr_apl: float = 0.0

    # Learning
    lr_cs_plus: float = 1.0
    cr_cs_minus: float = 0.10   # KcCoef depression rate during CS− (targeted inhibition)
    cr_cs_plus: float = 0.0     # KcCoef potentiation rate during CS+ (off in the paper model)
    cr_cs_plus_inhib: float = 0.0  # KcCoef depression rate during CS+ (APL active during CS+)
    lr_cs_minus: float = 0.12

    # MBON architecture
    # "two"  : two MBONs, choice = Σ(MBON_app − MBON_av) × rKC
    #          lr_cs_minus=0 → avoidance MBON never depressed (original R default)
    #          lr_cs_minus>0 → avoidance MBON also depressed by CS−
    # "one"  : single MBON, choice = Σ(MBON_app × rKC) only
    mbon_mode: str = "two"

    # CS− plasticity mode — controls what lr_cs_minus does during CS−/no-US presentations:
    # "av_mbon"   : depresses mbon_av for CS−-active KCs (two-MBON model, default)
    #               mbon_av[kc] *= (1 − lr_cs_minus)  →  KC→MBON_avoid weight decreases
    # "app_repot" : re-potentiates mbon_app above baseline (one-MBON model)
    #               mbon_app[kc] += lr_cs_minus × (1.5 − mbon_app[kc])
    #               KC→MBON_approach weight recovers / overshoots baseline during CS−
    #               At test: choice = Σ(mbon_app − mbon_av) with mbon_av frozen at 1
    #               = Σ(mbon_app − 1) × rKC × kc_coef
    cs_minus_mode: str = "app_repot"

    # Simulation
    cycles: int = 5
    trials: int = 100
    n_jobs: int = -1

    @property
    def n_pn(self) -> int:
        """Total PN count (gl * pn_per_gl)."""
        return self.gl * self.pn_per_gl

    @classmethod
    def from_toml(cls, path: Path | str = "configs/default.toml") -> "SimConfig":
        path = Path(path)
        with open(path, "rb") as f:
            raw = tomllib.load(f)

        # Flatten all sections into a single dict
        flat: dict = {}
        for value in raw.values():
            if isinstance(value, dict):
                flat.update(value)

        known = {f.name for f in fields(cls)}
        return cls(**{k: v for k, v in flat.items() if k in known})
