"""Conditioning paradigm definitions."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class Protocol(str, Enum):
    DC = "DC"   # Differential Conditioning:  A+ / B−
    NF = "NF"   # Feature-Negative Discrimination (FND): A+ / AB−
    NP = "NP"   # Negative Patterning:         A+ / B+ / AB−
    PF = "PF"   # Feature-Positive Discrimination (FPD): AB+ / A−
    PP = "PP"   # Positive Patterning:         AB+ / A− / B−
    SS = "SS"   # Similar Stimuli:             C1+ / C2−  (controlled overlap via Pa)
    RL = "RL"   # Reversal Learning:           DC (A+/B−) × cycles, then reverse (B+/A−) × cycles


@dataclass(frozen=True)
class TrialResult:
    """Performance index for one protocol, one cycle, one fly."""

    trial: int
    cycle: int
    protocol: Protocol
    ip: float                  # Performance Index
    cs_minus_avoidance: float  # raw choice score for the CS− odor
