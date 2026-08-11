#!/usr/bin/env python
"""Compare MB model variants against stored R data.

Generates figures/model_comparison.{svg,png} showing three model variants
side-by-side with the stored R reference (data/model_output/model_kc_modulation.csv).

Run from repo root:
    uv run python scripts/compare_model_variants.py
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from apl_kc_targeted_inhibition.model import (
    SimConfig, run_simulation, results_to_dataframe,
)

# ── Configuration ──────────────────────────────────────────────────────────────

TRIALS  = 100
CYCLES  = 5
N_JOBS  = -1
PROTOS  = ["DC", "NF", "NP"]

# Variants to compare
VARIANTS = [
    dict(label="2 MBONs\nasymmetric\n(lr_cs−=0)",
         cfg_kw=dict(mbon_mode="two_asym", lr_cs_minus=0.0)),
    dict(label="2 MBONs\nsymmetric\n(lr_cs−=1)",
         cfg_kw=dict(mbon_mode="two_sym",  lr_cs_minus=1.0)),
    dict(label="1 MBON\n(approach only)",
         cfg_kw=dict(mbon_mode="one",      lr_cs_minus=0.0)),
]

COLORS = ["#2166ac", "#d6604d", "#4dac26"]

# ── Helpers ────────────────────────────────────────────────────────────────────

def _normalise_cycles(df: pd.DataFrame) -> pd.DataFrame:
    """Make NbCycles column an integer regardless of '1 cycle' / 1 format."""
    col = "NbCycles"
    df[col] = df[col].astype(str).str.extract(r"(\d+)").astype(int)
    return df


def mean_se(df, proto, cycle_col="NbCycles"):
    sub = df[df["Protocol"] == proto].groupby(cycle_col)["IP"]
    m = sub.mean()
    se = sub.sem()
    return m, se


# ── Run simulations ────────────────────────────────────────────────────────────

def run_variant(cfg_kw: dict) -> pd.DataFrame:
    base = SimConfig.from_toml("configs/default.toml")
    for k, v in cfg_kw.items():
        setattr(base, k, v)
    base.trials = TRIALS
    base.cycles = CYCLES
    base.n_jobs = N_JOBS
    results = run_simulation(base)
    df = results_to_dataframe(results)
    df["NbCycles"] = df["NbCycles"].astype(int)
    return df


# ── Reference data ─────────────────────────────────────────────────────────────

def load_reference() -> pd.DataFrame:
    df = pd.read_csv("data/model_output/model_kc_modulation.csv")
    df = _normalise_cycles(df)
    return df


# ── Plot ───────────────────────────────────────────────────────────────────────

def make_comparison_plot(variant_dfs: list[pd.DataFrame], ref: pd.DataFrame) -> plt.Figure:
    n_proto = len(PROTOS)
    fig, axes = plt.subplots(
        len(VARIANTS) + 1, n_proto,
        figsize=(4 * n_proto, 3.5 * (len(VARIANTS) + 1)),
        sharey="col",
    )
    axes = np.array(axes)
    cycles = list(range(1, CYCLES + 1))

    row_labels = [v["label"] for v in VARIANTS] + ["R reference\n(stored data)"]
    dfs        = variant_dfs + [ref]
    row_colors = COLORS + ["#333333"]

    for row, (df, label, color) in enumerate(zip(dfs, row_labels, row_colors)):
        for col, proto in enumerate(PROTOS):
            ax = axes[row, col]
            m, se = mean_se(df, proto)
            m = m.reindex(cycles)
            se = se.reindex(cycles)

            ax.fill_between(cycles, m - se, m + se, alpha=0.18, color=color)
            ax.plot(cycles, m, "o-", color=color, lw=2, ms=5)
            ax.axhline(0, color="red", lw=1.2, ls=":")
            ax.set_title(proto if row == 0 else "", fontsize=11, fontweight="bold")
            ax.set_xticks(cycles)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)

            if col == 0:
                ax.set_ylabel(label, fontsize=9)
            if row == len(dfs) - 1:
                ax.set_xlabel("Training cycle", fontsize=9)

    fig.suptitle(
        "Model variant comparison\n"
        f"(mean ± SE, {TRIALS} flies, DC / NF / NP shown)",
        fontsize=12, y=1.01,
    )
    fig.tight_layout()
    return fig


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    ref = load_reference()
    print("R reference loaded.")

    variant_dfs = []
    for v in VARIANTS:
        print(f"Running: {v['label'].replace(chr(10), ' ')} …")
        df = run_variant(v["cfg_kw"])
        variant_dfs.append(df)
        # quick summary
        for p in PROTOS:
            c1 = df[(df.Protocol == p) & (df.NbCycles == 1)]["IP"].mean()
            c5 = df[(df.Protocol == p) & (df.NbCycles == 5)]["IP"].mean()
            print(f"  {p}: {c1:+.1f} → {c5:+.1f}")

    print("\nR reference means:")
    for p in PROTOS:
        c1 = ref[(ref.Protocol == p) & (ref.NbCycles == 1)]["IP"].mean()
        c5 = ref[(ref.Protocol == p) & (ref.NbCycles == 5)]["IP"].mean()
        print(f"  {p}: {c1:+.1f} → {c5:+.1f}")

    fig = make_comparison_plot(variant_dfs, ref)

    out = Path("figures")
    out.mkdir(exist_ok=True)
    for ext in ("svg", "png"):
        (out / ext).mkdir(exist_ok=True)
    fig.savefig(out / "svg" / "model_comparison.svg", bbox_inches="tight")
    fig.savefig(out / "png" / "model_comparison.png", dpi=150, bbox_inches="tight")
    print(f"\nSaved → figures/{{svg,png}}/model_comparison")


if __name__ == "__main__":
    main()
