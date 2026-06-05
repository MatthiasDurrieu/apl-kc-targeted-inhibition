#!/usr/bin/env python
"""Interactive parameter explorer for the APL-KC model.

Run from repo root:
    uv run streamlit run app/explorer.py
"""

import numpy as np
import pandas as pd
import plotly.colors as pc
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from apl_kc_targeted_inhibition.model import (
    SimConfig,
    run_simulation,
    results_to_dataframe,
)

# ── Premade configurations ──────────────────────────────────────────────────────
# Each entry maps slider keys → values. Keys match st.session_state widget keys.

PRESETS: dict[str, dict] = {
    "Full model (default.toml)": dict(
        trials=200, cycles=5,
        papl_test=6.0, papl_cs_plus=6.0, papl_cs_minus=6.0,
        spike_threshold=1.2,
        cr_cs_minus=0.10, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0,
        lr_cs_plus=1.0, lr_cs_minus=0.12,
        cs_minus_mode="app_repot",
    ),
    # ── Supp: APL engagement × KC plasticity ───────────────────────────────────
    "Supp R1 — No mechanism (dense, cr=0)": dict(
        trials=200, cycles=5,
        papl_test=1.0, papl_cs_plus=1.0, papl_cs_minus=1.0,
        spike_threshold=1.2,
        cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0,
        lr_cs_plus=1.0, lr_cs_minus=0.0,
    ),
    "Supp R2C1 — Sparse coding only (APL=6, cr=0)": dict(
        trials=200, cycles=5,
        papl_test=6.0, papl_cs_plus=6.0, papl_cs_minus=6.0,
        spike_threshold=1.2,
        cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0,
        lr_cs_plus=1.0, lr_cs_minus=0.0,
    ),
    "Supp R2C2 — Dense + symmetric KC depression": dict(
        trials=200, cycles=5,
        papl_test=1.0, papl_cs_plus=1.0, papl_cs_minus=1.0,
        spike_threshold=1.2,
        cr_cs_minus=0.3, cr_cs_plus=0.0, cr_cs_plus_inhib=0.3,
        lr_cs_plus=1.0, lr_cs_minus=0.0,
    ),
    "Supp R2C3 — Sparse + symmetric KC depression": dict(
        trials=200, cycles=5,
        papl_test=6.0, papl_cs_plus=6.0, papl_cs_minus=6.0,
        spike_threshold=1.2,
        cr_cs_minus=0.3, cr_cs_plus=0.0, cr_cs_plus_inhib=0.3,
        lr_cs_plus=1.0, lr_cs_minus=0.0,
    ),
    "Supp R3C1 — APL asymmetry only (CS+ dense, CS− sparse)": dict(
        trials=200, cycles=5,
        papl_test=6.0, papl_cs_plus=1.0, papl_cs_minus=6.0,
        spike_threshold=1.2,
        cr_cs_minus=0.0, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0,
        lr_cs_plus=1.0, lr_cs_minus=0.0,
    ),
    "Supp R3C2 — Dense + targeted inhibition + repot": dict(
        trials=200, cycles=5,
        papl_test=1.0, papl_cs_plus=1.0, papl_cs_minus=1.0,
        spike_threshold=1.2,
        cr_cs_minus=0.10, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0,
        lr_cs_plus=1.0, lr_cs_minus=0.12,
        cs_minus_mode="app_repot",
    ),
    "Supp R3C3 — Sparse + targeted inhibition + repot (full model)": dict(
        trials=200, cycles=5,
        papl_test=6.0, papl_cs_plus=6.0, papl_cs_minus=6.0,
        spike_threshold=1.2,
        cr_cs_minus=0.10, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0,
        lr_cs_plus=1.0, lr_cs_minus=0.12,
        cs_minus_mode="app_repot",
    ),
}

# ── Page config ────────────────────────────────────────────────────────────────

st.set_page_config(
    page_title="APL-KC Explorer",
    page_icon="🧠",
    layout="wide",
)
st.title("APL-KC Model Explorer")

# ── Sidebar ────────────────────────────────────────────────────────────────────

with st.sidebar:
    # ── Presets ───────────────────────────────────────────────────────────────
    st.header("Presets")
    preset_names = ["— manual —"] + list(PRESETS.keys())
    chosen = st.selectbox("Load a configuration", preset_names, key="preset_select")

    if st.button("Load", use_container_width=True, disabled=(chosen == "— manual —")):
        for k, v in PRESETS[chosen].items():
            st.session_state[k] = v
        st.rerun()

    st.divider()

    # ── Simulation ────────────────────────────────────────────────────────────
    st.header("Simulation")
    trials = st.slider("Flies (trials)", min_value=20, max_value=500, value=200, step=20,
                        key="trials")
    cycles = st.slider("Training cycles", min_value=1, max_value=10, value=5,
                        key="cycles")

    st.divider()
    st.header("APL — Sparse Coding")
    papl_test = st.slider(
        "PAPL test", 0.5, 10.0, 6.0, 0.1, key="papl_test",
        help=(
            "APL divisive-inhibition strength at test time. "
            "rKC = rKC / (PAPL × apl_coef). "
            "Higher = fewer KCs cross the spike threshold = sparser odour representation. "
            "Biological value ≈ 6 (≈7 % KCs active). "
            "Should match training PAPL to avoid training/test KC-population mismatch."
        ),
    )
    papl_cs_plus = st.slider(
        "PAPL CS+", 0.5, 10.0, 6.0, 0.1, key="papl_cs_plus",
        help=(
            "APL inhibition strength during CS+ (rewarded) presentations. "
            "In biology, dopamine released by the US partially suppresses APL during CS+, "
            "so this can be slightly lower than PAPL CS−. "
            "Full model: 6.0 (symmetric). "
            "Reducing below ~5.9 causes a training/test KC-population mismatch."
        ),
    )
    papl_cs_minus = st.slider(
        "PAPL CS−", 0.5, 10.0, 6.0, 0.1, key="papl_cs_minus",
        help=(
            "APL inhibition strength during CS− (unrewarded) presentations. "
            "At biological baseline ≈ 6. APL is fully active here, "
            "which (a) maintains sparse coding and (b) enables targeted inhibition "
            "of CS−-active KC→MBON weights via cr_cs− below."
        ),
    )
    spike_threshold = st.slider(
        "Spike threshold", 0.5, 3.0, 1.2, 0.1, key="spike_threshold",
        help=(
            "Minimum post-inhibition excitation for a KC to fire (binary threshold). "
            "rKC[kc] = 1 if rKC[kc] ≥ threshold, else 0. "
            "Default 1.2 → ≈7 % of KCs active per odour at PAPL=6, "
            "matching in-vivo sparse coding in Drosophila."
        ),
    )

    st.divider()
    st.header("KC→MBON Weight Plasticity")
    st.caption(
        "All parameters below modify **KC→MBON synaptic weights** — "
        "how strongly each KC recruits the approach or avoidance MBON. "
        "They do not directly change KC spiking activity."
    )
    cs_minus_mode = st.radio(
        "CS− plasticity target",
        options=["app_repot", "av_mbon"],
        format_func=lambda m: {
            "av_mbon":   "Two-MBON: depress avoidance MBON_av",
            "app_repot": "One-MBON: re-potentiate approach MBON_app",
        }[m],
        key="cs_minus_mode",
        help=(
            "**Two-MBON (av_mbon):** CS−/no-US weakens the avoidance KC→MBON weights "
            "(mbon_av). At test: Choice = Σ(MBON_app − MBON_av) × rKC × kc_coef.\n\n"
            "**One-MBON (app_repot):** CS−/no-US re-potentiates approach KC→MBON "
            "weights above baseline (mbon_app, ceiling 1.5). MBON_av stays frozen at 1. "
            "At test: Choice = Σ(MBON_app − 1) × rKC × kc_coef. "
            "CS−-specific KCs end up above baseline; CS+-KCs are depressed below it."
        ),
    )
    lr_cs_plus = st.slider(
        "lr CS+  — approach MBON depression", 0.0, 2.0, 1.0, 0.1, key="lr_cs_plus",
        help=(
            "Per-KC learning rate: how much each active KC's contribution to the "
            "approach MBON (MBON_app) is weakened per CS+/US trial. "
            "mbon_app[kc] *= (1 − lr_cs+). "
            "Drives aversive memory: fly avoids the CS+ odour. Default = 1.0."
        ),
    )
    lr_cs_minus = st.slider(
        "lr CS−  — MBON plasticity rate (CS−/no-US)", 0.0, 1.0, 0.12, 0.01, key="lr_cs_minus",
        help=(
            "Per-KC learning rate for CS−/no-US plasticity — effect depends on mode above:\n\n"
            "**app_repot** (default): re-potentiates MBON_app above baseline. "
            "mbon_app[kc] += lr × (1.5 − mbon_app[kc]). "
            "CS−-specific KCs exceed baseline → fly approaches CS−. "
            "Needs ~2.4× more lr than av_mbon for same effect. Default = 0.12.\n\n"
            "**av_mbon**: depresses avoidance MBON. "
            "mbon_av[kc] *= (1 − lr). Default equivalent ≈ 0.05."
        ),
    )
    cr_cs_minus = st.slider(
        "cr CS−  — targeted KC→MBON inhibition (APL)", 0.0, 1.0, 0.10, 0.01,
        key="cr_cs_minus",
        help=(
            "Rate at which APL activity during CS− depresses CS−-active KC→MBON weights "
            "(kc_coef). Acts on BOTH approach and avoidance MBONs proportionally. "
            "Effect: KCs that fired during CS− contribute less at test — "
            "specifically reducing the confounding overlap signal in compound odours. "
            "Biologically: APL is GABAergic onto KC dendrites; reduces synaptic output. "
            "Critical for NP: decorrelates AB from A and B individually. Default = 0.10."
        ),
    )

    with st.expander("Legacy parameters (not used in default model)"):
        st.caption(
            "These parameters have no established biological mechanism "
            "and are excluded from the current model. Kept for historical comparison only."
        )
        cr_cs_plus = st.slider(
            "cr CS+  — KC potentiation [LEGACY]", 0.0, 1.0, 0.0, 0.01,
            key="cr_cs_plus",
            help=(
                "[LEGACY — not biologically supported] "
                "Would increase kc_coef for CS+-active KCs. "
                "Previously used to produce DC/NF trial effects, "
                "now replaced by lr_cs− (avoidance MBON depression). "
                "Set to 0 in all current configurations."
            ),
        )
        cr_cs_plus_inhib = st.slider(
            "cr CS+ inhib  — symmetric KC depression [LEGACY]", 0.0, 1.0, 0.0, 0.01,
            key="cr_cs_plus_inhib",
            help=(
                "[LEGACY] Would depress kc_coef for CS+-active KCs (symmetric with cr_cs−). "
                "Previously used to model equal depression for CS+ and CS−. "
                "Set to 0 in all current configurations."
            ),
        )

    with st.expander("Advanced / Architecture"):
        n_kc    = st.slider("Kenyon cells", 200, 4000, 2000, 100, key="n_kc",
                             help="Number of KCs in the Mushroom Body. Default 2000 matches Drosophila anatomy.")
        connect = st.number_input("PN→KC connectivity", 0.01, 0.15, 0.043, 0.001,
                                   format="%.3f", key="connect",
                                   help="Probability that a given PN synapses onto a given KC. Default 0.043 → ~8.8 % KCs active at PAPL=1.")
        mbon_mode = st.selectbox(
            "MBON mode", ["two", "two_asym", "one"], index=0, key="mbon_mode",
            help=(
                "two: symmetric two-MBON model (approach + avoidance, both plastic). "
                "two_asym: approach MBON frozen at kc=1 (LearningModel_2_2MBONS). "
                "one: approach MBON only."
            ),
        )
        n_jobs = st.selectbox("Parallel jobs (n_jobs)", [-1, 1, 2, 4, 8], index=0, key="n_jobs")

    st.divider()
    if st.button("Reset to defaults", use_container_width=True):
        for k in ["trials", "cycles", "papl_test", "papl_cs_plus", "papl_cs_minus",
                  "spike_threshold", "cr_cs_minus", "cr_cs_plus", "cr_cs_plus_inhib",
                  "lr_cs_plus", "lr_cs_minus", "cs_minus_mode",
                  "n_kc", "connect", "mbon_mode", "n_jobs", "preset_select"]:
            if k in st.session_state:
                del st.session_state[k]
        st.rerun()

# ── Protocol selection ─────────────────────────────────────────────────────────

st.subheader("Protocols to display")
all_protos = ["DC", "NF", "NP", "PF", "PP", "SS", "RL"]
defaults   = {"DC", "NF", "NP"}
proto_cols = st.columns(len(all_protos))
selected   = [p for p, col in zip(all_protos, proto_cols)
              if col.checkbox(p, value=(p in defaults))]

# ── Run button ─────────────────────────────────────────────────────────────────

run_col, info_col = st.columns([1, 4])
run = run_col.button("▶  Run simulation", type="primary", use_container_width=True)

preset_label = f" · **{chosen}**" if chosen != "— manual —" else ""
info_col.caption(
    f"Will simulate **{trials} flies** × **{cycles} cycles** "
    f"across {len(all_protos)} protocols in parallel (n_jobs={n_jobs})."
    + preset_label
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
        cs_minus_mode=cs_minus_mode,
    )

    with st.spinner(f"Simulating {trials} flies × {cycles} cycles …"):
        results = run_simulation(cfg)
        df = results_to_dataframe(results)

    df["NbCycles"] = df["NbCycles"].astype(str)
    cycles_str = [str(c) for c in range(1, cycles + 1)]

    # Viridis palette (sampled 0.1 → 0.9 to match publication figures)
    viridis = pc.sample_colorscale("Viridis", np.linspace(0.1, 0.9, cycles).tolist())
    palette = {str(c): col for c, col in zip(range(1, cycles + 1), viridis)}

    # ── Plot ──────────────────────────────────────────────────────────────────

    sub = df[df["Protocol"].isin(selected)].copy()

    fig = px.box(
        sub,
        x="NbCycles",
        y="IP",
        color="NbCycles",
        facet_col="Protocol",
        category_orders={"NbCycles": cycles_str, "Protocol": selected},
        color_discrete_map=palette,
        points=False,
        labels={"NbCycles": "Training cycle", "IP": "IP (model units)"},
        template="simple_white",
        height=440,
    )

    # Unfilled boxes (outline only) — matches publication figure style
    fig.update_traces(fillcolor="rgba(0,0,0,0)", line_width=1.5, whiskerwidth=0.6)

    # Red dashed reference line at y = 0
    fig.add_hline(y=0, line_color="red", line_dash="dot", line_width=1)

    # Strip "Protocol=" prefix from facet titles
    fig.for_each_annotation(lambda a: a.update(
        text=f"<b>{a.text.split('=')[-1]}</b>", font_size=13
    ))

    # Share y-axis across facets so you can compare protocol heights
    fig.update_yaxes(matches="y", showticklabels=True)

    fig.update_xaxes(title_text="")

    fig.update_layout(
        legend_title_text="Training cycle",
        legend=dict(orientation="v", x=1.01, y=0.5),
        margin=dict(t=60, b=50, l=70, r=120),
    )

    st.plotly_chart(fig, use_container_width=True)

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
