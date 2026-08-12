#!/usr/bin/env python
"""Interactive parameter explorer for the APL-KC model.

Run from repo root:
    uv run streamlit run app/explorer.py
"""

import io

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
from apl_kc_targeted_inhibition.model.door import (
    DEFAULT_ODOR_DIR,
    available_door_odors,
    build_door_odor_patterns,
)

# ── Model architecture ───────────────────────────────────────────────────────────
# Each entry -> (mbon_mode, cs_minus_mode) passed straight into SimConfig.
# "Symmetric two-MBON" is the historical R model (R/model/LearningModel_3_2_MBONS.R
# + MB_process_TwoMBON_New.R): MBON_R depressed by CS+/US (LR_CSplus), MBON_NR
# *independently* depressed by CS−/no-US (its own rate, LR_CSmin) -- both MBONs
# plastic, each by its own matching contingency. Mathematically this is exactly
# mbon_mode="two" + cs_minus_mode="av_mbon" in the current model code; it's
# named/exposed here as its own architecture so it doesn't require understanding
# two separately-crossed controls to find.
ARCHITECTURES: dict[str, tuple[str, str]] = {
    "Two MBONs — approach re-potentiated by CS− (the paper's model)": ("two", "app_repot"),
    "Two MBONs — symmetric (each depressed by its own contingency)": ("two", "av_mbon"),
    "One MBON — approach only": ("one", "app_repot"),
}

# ── Premade configurations ──────────────────────────────────────────────────────
# Each entry maps slider keys → values. Keys match st.session_state widget keys.

PRESETS: dict[str, dict] = {
    "Full model (default.toml)": dict(
        trials=200, cycles=5,
        papl_test=6.0, papl_cs_plus=6.0, papl_cs_minus=6.0,
        spike_threshold=1.2,
        cr_cs_minus=0.10, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0,
        lr_cs_plus=1.0, lr_cs_minus=0.12,
        model_architecture="Two MBONs — approach re-potentiated by CS− (the paper's model)",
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
        cr_cs_minus=0.10, cr_cs_plus=0.0, cr_cs_plus_inhib=0.10,
        lr_cs_plus=1.0, lr_cs_minus=0.12,
        model_architecture="Two MBONs — approach re-potentiated by CS− (the paper's model)",
    ),
    "Supp R2C3 — Sparse + symmetric KC depression": dict(
        trials=200, cycles=5,
        papl_test=6.0, papl_cs_plus=6.0, papl_cs_minus=6.0,
        spike_threshold=1.2,
        cr_cs_minus=0.10, cr_cs_plus=0.0, cr_cs_plus_inhib=0.10,
        lr_cs_plus=1.0, lr_cs_minus=0.12,
        model_architecture="Two MBONs — approach re-potentiated by CS− (the paper's model)",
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
        model_architecture="Two MBONs — approach re-potentiated by CS− (the paper's model)",
    ),
    "Supp R3C3 — Sparse + targeted inhibition + repot (full model)": dict(
        trials=200, cycles=5,
        papl_test=6.0, papl_cs_plus=6.0, papl_cs_minus=6.0,
        spike_threshold=1.2,
        cr_cs_minus=0.10, cr_cs_plus=0.0, cr_cs_plus_inhib=0.0,
        lr_cs_plus=1.0, lr_cs_minus=0.12,
        model_architecture="Two MBONs — approach re-potentiated by CS− (the paper's model)",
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

    # ── Odours ────────────────────────────────────────────────────────────────
    st.header("Odours")
    st.caption(
        "Leave both as **Random** to reproduce the paper's main result "
        "(100 randomly generated odour pairs per run). Pick two real odours "
        "instead to test the model against that specific pair — only the "
        "PN→KC wiring is randomised across flies in that case, and protocol "
        "SS is unavailable (it needs an independently generated 'similar "
        "pair', undefined for two named odours)."
    )

    uploaded = st.file_uploader(
        "Import odour", type=["xlsx", "xls"], key="custom_odor_upload",
        help=(
            "Upload a DoOR-exported odour response profile if the odour you "
            "want isn't already in the dropdowns below. Must be an .xlsx/.xls "
            "file in the format exported by the DoOR database "
            "(door.uni-koeln.de) for a single odour: one row per receptor, "
            "with at least 'ORs' and 'Response' columns."
        ),
    )
    if uploaded is not None:
        custom_odors = st.session_state.setdefault("custom_odors", {})
        if uploaded.name not in custom_odors:
            custom_odors[uploaded.name] = uploaded.getvalue()
            st.success(f"Imported '{uploaded.name}' — now selectable below.")

    custom_odors = st.session_state.get("custom_odors", {})
    odor_options = ["Random"] + available_door_odors(DEFAULT_ODOR_DIR) + sorted(custom_odors)

    odor_a_col, odor_b_col = st.columns(2)
    odor_a_choice = odor_a_col.selectbox("Odour A", odor_options, key="odor_a_choice")
    odor_b_choice = odor_b_col.selectbox("Odour B", odor_options, key="odor_b_choice")

    fixed_odor_pair = odor_a_choice != "Random" and odor_b_choice != "Random"
    if (odor_a_choice == "Random") != (odor_b_choice == "Random"):
        st.warning("Set **both** Odour A and Odour B to a real odour, or leave both as Random.")

    def _odor_source(choice: str):
        """Resolve a dropdown choice to whatever build_door_odor_patterns can read."""
        if choice in custom_odors:
            buf = io.BytesIO(custom_odors[choice])
            buf.name = choice
            return buf
        return DEFAULT_ODOR_DIR / choice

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
    model_architecture = st.selectbox(
        "Model architecture", list(ARCHITECTURES.keys()), index=0, key="model_architecture",
        help=(
            "**Two MBONs — approach re-potentiated (default, the paper's model):** "
            "CS−/no-US re-potentiates approach KC→MBON weights above baseline "
            "(mbon_app, ceiling 1.5); mbon_av stays frozen at 1 (not plastic). "
            "At test: Choice = Σ(mbon_app − 1) × rKC × kc_coef. "
            "CS−-specific KCs end up above baseline; CS+-KCs are depressed below it.\n\n"
            "**Two MBONs — symmetric:** the historical alternative model "
            "(R/model/LearningModel_3_2_MBONS.R): both MBONs are plastic, each "
            "depressed by its own matching contingency — mbon_app by CS+/US "
            "(lr_cs_plus), mbon_av *independently* by CS−/no-US (lr_cs_minus). "
            "At test: Choice = Σ(mbon_app − mbon_av) × rKC × kc_coef. "
            "lr_cs_minus needs a smaller value here (~0.05) for a comparable "
            "effect size to the default architecture's ~0.12.\n\n"
            "**One MBON:** single approach-only pathway, Choice = Σ(mbon_app × rKC). "
            "CS−/no-US still re-potentiates mbon_app as in the default architecture; "
            "there is no separate avoidance pathway to depress instead."
        ),
    )
    mbon_mode, cs_minus_mode = ARCHITECTURES[model_architecture]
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

    with st.expander("Legacy / diagnostic parameters (0 in the paper's model)"):
        st.caption(
            "Both parameters below are 0 in the paper's reported model (Full model "
            "preset). cr_cs_plus has no established biological mechanism and is not "
            "used in any reported result. cr_cs_plus_inhib *is* used, but only as a "
            "diagnostic manipulation in Fig. S4 (Supp R2C2/R2C3 presets — APL engaged "
            "symmetrically during CS+ and CS−, shown to be harmful/insufficient)."
        )
        cr_cs_plus = st.slider(
            "cr CS+  — KC potentiation [not biologically supported]", 0.0, 1.0, 0.0, 0.01,
            key="cr_cs_plus",
            help=(
                "Would increase kc_coef for CS+-active KCs. "
                "Not used to produce any result in the paper; kept only for "
                "historical comparison. Default = 0."
            ),
        )
        cr_cs_plus_inhib = st.slider(
            "cr CS+ inhib  — symmetric KC depression during CS+", 0.0, 1.0, 0.0, 0.01,
            key="cr_cs_plus_inhib",
            help=(
                "Depresses kc_coef for CS+-active KCs (symmetric with cr_cs−). "
                "0 in the paper's main model, but set >0 by the Supp R2C2/R2C3 "
                "presets to reproduce Fig. S4's 'APL engaged during both CS+ and "
                "CS−' condition. Default = 0."
            ),
        )

    with st.expander("Advanced / Architecture"):
        n_kc    = st.slider("Kenyon cells", 200, 4000, 2000, 100, key="n_kc",
                             help="Number of KCs in the Mushroom Body. Default 2000 matches Drosophila anatomy.")
        connect = st.number_input("PN→KC connectivity", 0.01, 0.15, 0.046, 0.001,
                                   format="%.3f", key="connect",
                                   help="Probability that a given PN synapses onto a given KC. Default 0.046 (≈6.8 PN inputs/KC) matches the paper's model.")
        n_jobs = st.selectbox("Parallel jobs (n_jobs)", [-1, 1, 2, 4, 8], index=0, key="n_jobs")

    st.divider()
    if st.button("Reset to defaults", use_container_width=True):
        for k in ["trials", "cycles", "papl_test", "papl_cs_plus", "papl_cs_minus",
                  "spike_threshold", "cr_cs_minus", "cr_cs_plus", "cr_cs_plus_inhib",
                  "lr_cs_plus", "lr_cs_minus", "model_architecture",
                  "n_kc", "connect", "n_jobs", "preset_select",
                  "odor_a_choice", "odor_b_choice"]:
            if k in st.session_state:
                del st.session_state[k]
        st.rerun()

# ── Protocol selection ─────────────────────────────────────────────────────────

st.subheader("Protocols to display")
all_protos = ["DC", "NF", "NP", "PF", "PP", "SS", "RL"]
defaults   = {"DC", "NF", "NP"}
proto_cols = st.columns(len(all_protos))
selected = []
for p, col in zip(all_protos, proto_cols):
    if p == "SS" and fixed_odor_pair:
        col.checkbox(p, value=False, disabled=True,
                     help="Unavailable for a fixed real odour pair (see Odours in the sidebar).")
    elif p == "SS":
        if col.checkbox(p, value=(p in defaults),
                         help="Similar Stimuli (C1+/C2−, controlled overlap via Pa) — "
                              "exploratory; not discussed or shown anywhere in the manuscript."):
            selected.append(p)
    elif col.checkbox(p, value=(p in defaults)):
        selected.append(p)

# ── Run button ─────────────────────────────────────────────────────────────────

run_col, info_col = st.columns([1, 4])
run = run_col.button("▶  Run simulation", type="primary", use_container_width=True)

preset_label = f" · **{chosen}**" if chosen != "— manual —" else ""
odor_label = f" · odours: **{odor_a_choice}** vs **{odor_b_choice}**" if fixed_odor_pair else " · odours: **Random**"
info_col.caption(
    f"Will simulate **{trials} flies** × **{cycles} cycles** "
    f"across {len(all_protos)} protocols in parallel (n_jobs={n_jobs})."
    + preset_label + odor_label
)

# ── Simulation ─────────────────────────────────────────────────────────────────

if run:
    if not selected:
        st.warning("Select at least one protocol above.")
        st.stop()

    if (odor_a_choice == "Random") != (odor_b_choice == "Random"):
        st.error("Set both Odour A and Odour B to a real odour, or leave both as Random, then run again.")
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

    fixed_odors = None
    if fixed_odor_pair:
        try:
            od_a, od_b, od_ab, gl, diag = build_door_odor_patterns(
                _odor_source(odor_a_choice), _odor_source(odor_b_choice),
                cfg.pn_per_gl, name_a=odor_a_choice, name_b=odor_b_choice,
            )
        except ValueError as e:
            st.error(str(e))
            st.stop()
        cfg.gl = gl  # this odour pair's own receptor-channel count, not the 49 synthetic glomeruli
        fixed_odors = (od_a, od_b, od_ab)
        st.info(
            f"Fixed odour pair **{odor_a_choice}** vs **{odor_b_choice}**: {gl} DoOR receptor "
            f"channels, active fraction A={diag['active_frac_a']:.2f} B={diag['active_frac_b']:.2f} "
            f"AB={diag['active_frac_ab']:.2f}, raw response correlation r={diag['raw_correlation']:.2f}. "
            "Only PN→KC wiring is randomised across flies — every fly shares this odour identity."
        )

    with st.spinner(f"Simulating {trials} flies × {cycles} cycles …"):
        results = run_simulation(cfg, fixed_odors=fixed_odors)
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
