"""Post-processing: convert TrialResult records to a tidy DataFrame."""

from __future__ import annotations

import pandas as pd

from .paradigm import TrialResult


def results_to_dataframe(results: list[TrialResult]) -> pd.DataFrame:
    """Convert a flat list of TrialResult records to a DataFrame.

    Output columns match the R model's DataSim export:
      Trial, NbCycles, Protocol, IP, CS_min_avoidance, NormIP
    """
    df = pd.DataFrame(
        {
            "Trial":             r.trial,
            "NbCycles":          r.cycle,
            "Protocol":          r.protocol.value,
            "IP":                r.ip,
            "CS_min_avoidance":  r.cs_minus_avoidance,
        }
        for r in results
    )
    max_ip = df["IP"].max()
    df["NormIP"] = df["IP"] / max_ip if max_ip != 0 else 0.0
    return df


def summary_stats(df: pd.DataFrame) -> pd.DataFrame:
    """Per-protocol, per-cycle mean ± SD of IP across flies."""
    return (
        df.groupby(["Protocol", "NbCycles"])["IP"]
        .agg(mean="mean", sd="std", n="count")
        .reset_index()
    )
