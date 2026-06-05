#!/usr/bin/env python
"""Interactive parameter explorer for the APL-KC model.

Run from repo root:
    uv run streamlit run app/explorer.py
"""

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import streamlit as st

from apl_kc_targeted_inhibition.model import (
    SimConfig,
    run_simulation,
    results_to_dataframe,
)

# ── Page config ────────────────────────────────────────────────────────────────

st.set_page_config(
    page_title="APL-KC Explorer",
    page_icon="🧠",
    layout="wide",
)
st.title("APL-KC Model Explorer")

# ── Sidebar ────────────────────────────────────────────────────────────────────

with st.sidebar:
    st.header("Simulation")
    trials = st.slider("Flies (trials)", min_value=20, max_value=500, value=200, step=20)
    cycles = st.slider("Training cycles", min_value=1, max_value=10, value=5)

    st.divider()
    st.header("APL & Sparseness")
    papl_test     = st.slider("PAPL test",  0.5, 10.0, 6.0, 0.5,
                               help="APL strength at test — higher = sparser KC activity")
    papl_cs_plus  = st.slider("PAPL CS+",   0.5, 10.0, 6.0, 0.5,
                               help="APL strength during CS+ training")
    papl_cs_minus = st.slider("PAPL CS−",   0.5, 10.0, 6.0, 0.5,
                               help="APL strength during CS− training")
    spike_threshold = st.slider("Spike threshold", 0.5, 3.0, 1.2, 0.1,
                                 help="KC firing threshold (higher = sparser)")

    st.divider()
    st.header("KC Plasticity")
    cr_cs_minus      = st.slider("cr CS− (targeted inhibition)", 0.0, 1.0, 0.3, 0.05,
                                  help="KcCoef depression during CS− presentations")
    cr_cs_plus       = st.slider("cr CS+ (KC potentiation)",     0.0, 1.0, 0.1, 0.05,
                                  help="KcCoef potentiation during CS+ presentations")
    cr_cs_plus_inhib = st.slider("cr CS+ inhib",                 0.0, 1.0, 0.0, 0.05,
                                  help="KcCoef depression when US=True (APL active during CS+)")

    st.divider()
    st.header("MBON Plasticity")
    lr_cs_plus  = st.slider("lr CS+ (approach MBON depression)", 0.0, 2.0, 1.0, 0.1)
    lr_cs_minus = st.slider("lr CS− (avoid MBON depression)",    0.0, 1.0, 0.0, 0.05)

    with st.expander("Advanced / Architecture"):
        n_kc      = st.slider("Kenyon cells", 200, 4000, 2000, 100)
        connect   = st.number_input("PN→KC connectivity", 0.01, 0.15, 0.043, 0.001,
                                     format="%.3f")
        mbon_mode = st.selectbox("MBON mode", ["two", "two_asym", "one"], index=0,
                                  help="two = symmetric; two_asym = CS+ frozen at kc=1 (LearningModel_2_2MBONS); one = approach only")
        n_jobs    = st.selectbox("Parallel jobs (n_jobs)", [-1, 1, 2, 4, 8], index=0)

    st.divider()
    if st.button("Reset to defaults", use_container_width=True):
        st.rerun()

# ── Protocol selection ─────────────────────────────────────────────────────────

st.subheader("Protocols to display")
proto_cols = st.columns(6)
all_protos = ["DC", "NF", "NP", "PF", "PP", "SS"]
defaults   = {"DC", "NF", "NP"}
selected   = [p for p, col in zip(all_protos, proto_cols)
              if col.checkbox(p, value=(p in defaults))]

# ── Run button ─────────────────────────────────────────────────────────────────

run_col, info_col = st.columns([1, 4])
run = run_col.button("▶  Run simulation", type="primary", use_container_width=True)
info_col.caption(
    f"Will simulate **{trials} flies** × **{cycles} cycles** "
    f"across {len(all_protos)} protocols in parallel (n_jobs={n_jobs})."
)

# ── Simulation ─────────────────────────────────────────────────────────────────

if run:
    if not selected:
        st.warning("Select at least one protocol above.")
        st.stop()

    cfg = SimConfig(
        trials=trials,
        cycles=cycles,
        n_jobs=n_jobs,
        papl_test=papl_test,
        papl_cs_plus=papl_cs_plus,
        papl_cs_minus=papl_cs_minus,
        spike_threshold=spike_threshold,
        cr_cs_minus=cr_cs_minus,
        cr_cs_plus=cr_cs_plus,
        cr_cs_plus_inhib=cr_cs_plus_inhib,
        lr_cs_plus=lr_cs_plus,
        lr_cs_minus=lr_cs_minus,
        n_kc=n_kc,
        connect=float(connect),
        mbon_mode=mbon_mode,
    )

    with st.spinner(f"Simulating {trials} flies × {cycles} cycles …"):
        results = run_simulation(cfg)
        df = results_to_dataframe(results)

    df["NbCycles"] = df["NbCycles"].astype(str)
    cycles_str = [str(c) for c in range(1, cycles + 1)]

    palette = {
        str(c): tuple(plt.cm.viridis(x))
        for c, x in zip(range(1, cycles + 1), np.linspace(0.1, 0.9, cycles))
    }

    # ── Plot ──────────────────────────────────────────────────────────────────

    n = len(selected)
    fig, axes = plt.subplots(1, n, figsize=(4.5 * n, 4.5), sharey=True, squeeze=False)
    axes = axes[0]

    for i, (proto, ax) in enumerate(zip(selected, axes)):
        sub = df[df["Protocol"] == proto]
        sns.boxplot(
            ax=ax,
            data=sub,
            x="Protocol",
            y="IP",
            hue="NbCycles",
            hue_order=cycles_str,
            palette=palette,
            fill=False,
            fliersize=0,
            linewidth=1.2,
            width=0.6,
        )
        ax.axhline(0, color="red", lw=1.0, ls=":")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.get_legend().remove()
        ax.set_title(proto, fontsize=13, fontweight="bold")
        ax.set_xlabel("")
        if i > 0:
            ax.set_ylabel("")
        else:
            ax.set_ylabel("IP (model units)", fontsize=10)

    handles = [
        plt.Line2D([0], [0], color=palette[str(c)], lw=2, label=f"Cycle {c}")
        for c in range(1, cycles + 1)
    ]
    axes[-1].legend(handles=handles, title="Training cycle",
                    fontsize=8, title_fontsize=8, loc="upper right", frameon=False)

    fig.tight_layout()
    st.pyplot(fig, use_container_width=True)
    plt.close(fig)

    # ── Summary table ─────────────────────────────────────────────────────────

    st.subheader("Summary: median IP (cycle 1 → cycle N)")
    rows = []
    for proto in selected:
        sub1 = df[(df.Protocol == proto) & (df.NbCycles == "1")]["IP"]
        subN = df[(df.Protocol == proto) & (df.NbCycles == str(cycles))]["IP"]
        rows.append({
            "Protocol": proto,
            "Cycle 1 median": round(sub1.median(), 1),
            "Cycle 1 IQR":    round(sub1.quantile(0.75) - sub1.quantile(0.25), 1),
            f"Cycle {cycles} median": round(subN.median(), 1),
            f"Cycle {cycles} IQR":    round(subN.quantile(0.75) - subN.quantile(0.25), 1),
            "Trend": "↑" if subN.median() > sub1.median() else ("↓" if subN.median() < sub1.median() else "—"),
        })
    st.dataframe(pd.DataFrame(rows), hide_index=True, use_container_width=True)
