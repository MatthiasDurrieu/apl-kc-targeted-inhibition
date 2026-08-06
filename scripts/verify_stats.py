#!/usr/bin/env python
"""Verify and regenerate all behavioural statistics from the raw data.

Computes every behavioural statistic (one-way ANOVA on genotype
within each condition, Tukey HSD pairwise comparisons, and — consistently for
every group — one-sample t-tests against chance level 0), plus two-way ANOVAs
for the repetition x genotype interactions.  Prints a comparison against the
values obtained with the R implementation (R/) for a side-by-side cross-check.

Run:  uv run python scripts/verify_stats.py     (needs only numpy + pandas)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from apl_kc_targeted_inhibition import stats as st  # noqa: E402

GENO3 = ["ShiXIIIxCS", "ShiXIIIxVT43924", "CSxVT43924"]


def _p(x):
    return st.fmt_p(x)


def anova_block(title, sub, order, r_ref=""):
    print(f"\n### {title}")
    if r_ref:
        print(f"   R implementation gives: {r_ref}")
    groups = [sub[sub["Genotype"] == g]["IP"].values for g in order]
    a = st.oneway_anova(groups)
    print(f"   ANOVA  F{a.df1},{a.df2} = {a.f:.2f}   p = {_p(a.p)}   (n={a.grand_n})")
    if a.p < 0.05:
        for t in st.tukey_hsd({g: sub[sub["Genotype"] == g]["IP"].values for g in order}):
            print(f"   Tukey  {t.a:16s} vs {t.b:16s}  Δ={t.diff:+.3f}  p={_p(t.p)}")
    print("   chance (one-sample t vs 0):")
    for g in order:
        x = sub[sub["Genotype"] == g]["IP"].values
        tt = st.ttest_1samp(x, 0.0)
        star = "  *" if tt.p < 0.05 else ""
        print(f"     {g:18s} mean={tt.mean:+.3f}  t({tt.df})={tt.t:+.2f}  p={_p(tt.p)}{star}")


def two_way(title, sub, factor2, r_ref=""):
    """Two-way ANOVA IP ~ Genotype * factor2 (nested-model F for each term)."""
    print(f"\n### {title}")
    if r_ref:
        print(f"   R implementation gives: {r_ref}")
    d = sub.dropna(subset=["IP", "Genotype", factor2]).copy()
    y = d["IP"].values.astype(float)
    g = pd.Categorical(d["Genotype"]).codes
    f = pd.Categorical(d[factor2]).codes

    def dummies(codes):
        k = codes.max() + 1
        return np.array([(codes == i).astype(float) for i in range(1, k)]).T

    G, F = dummies(g), dummies(f)
    inter = np.hstack([G[:, [i]] * F[:, [j]] for i in range(G.shape[1])
                       for j in range(F.shape[1])]) if G.size and F.size else np.empty((len(y), 0))
    one = np.ones((len(y), 1))

    def ssr(X):
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        r = y - X @ beta
        return float(r @ r), X.shape[1]

    full = np.hstack([one, G, F, inter])
    ssr_full, p_full = ssr(full)
    df_res = len(y) - p_full
    mse = ssr_full / df_res
    for name, drop in [("Genotype", G), (factor2, F), ("Genotype:" + factor2, inter)]:
        cols = [one]
        for blk, bname in [(G, "Genotype"), (F, factor2), (inter, "Genotype:" + factor2)]:
            if bname != name and blk.size:
                cols.append(blk)
        reduced = np.hstack(cols)
        ssr_r, _ = ssr(reduced)
        df1 = drop.shape[1]
        if df1 == 0:
            continue
        fstat = ((ssr_r - ssr_full) / df1) / mse
        print(f"   {name:22s} F{df1},{df_res} = {fstat:.2f}   p = {_p(st.f_sf(fstat, df1, df_res))}")


def _design(df, terms):
    """Build [intercept | dummy blocks] for a list of terms (str or tuple)."""
    import numpy as np
    cols = [np.ones((len(df), 1))]
    blocks = {}
    codes = {c: pd.Categorical(df[c]).codes for c in
             {t for term in terms for t in ((term,) if isinstance(term, str) else term)}}

    def dums(c):
        k = int(codes[c].max()) + 1
        if k <= 1:                       # constant within this subset → no columns
            return np.zeros((len(df), 0))
        return np.array([(codes[c] == i).astype(float) for i in range(1, k)]).T

    for term in terms:
        if isinstance(term, str):
            B = dums(term)
        else:
            mats = [dums(t) for t in term]
            B = mats[0]
            for m in mats[1:]:
                if B.shape[1] == 0 or m.shape[1] == 0:
                    B = np.zeros((len(df), 0)); break
                B = np.hstack([B[:, [i]] * m[:, [j]]
                               for i in range(B.shape[1]) for j in range(m.shape[1])])
        blocks[term] = B
        if B.shape[1]:
            cols.append(B)
    return np.hstack(cols), blocks


def model_ftest(df, terms, target, label, r_ref=""):
    """Type-II-style F for `target` term in model `terms`, dropping it and refitting."""
    import numpy as np
    d = df.dropna(subset=["IP"] + list({t for tm in terms for t in ((tm,) if isinstance(tm, str) else tm)})).copy()
    y = d["IP"].values.astype(float)
    full, blocks = _design(d, terms)

    def ssr(X):
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        r = y - X @ beta
        return float(r @ r)

    ssr_full = ssr(full)
    p_full = full.shape[1]
    df_res = len(y) - p_full
    # reduced = drop target block
    keep = [np.ones((len(d), 1))] + [blocks[t] for t in terms if t != target]
    reduced = np.hstack(keep)
    df1 = blocks[target].shape[1]
    fstat = ((ssr(reduced) - ssr_full) / df1) / (ssr_full / df_res)
    print(f"\n### {label}")
    if r_ref:
        print(f"   R implementation gives: {r_ref}")
    tt = target if isinstance(target, str) else ":".join(target)
    print(f"   model {terms}")
    print(f"   {tt}: F{df1},{df_res} = {fstat:.2f}  p = {_p(st.f_sf(fstat, df1, df_res))}  (n={len(y)})")


def main():
    # map original workbook sheet names -> the per-experiment CSVs
    sheet2csv = {
        "Fig1 (2)": "apl_block_DC_NF_NP", "Fig2": "apl_block_SS_PF_PP",
        "GadTbh": "rnai_gad_tbh_NP", "Fig3": "apl_block_NF_1v5cycles",
        "Fig3_2": "apl_block_CS_selective_stats", "Fig5": "apl_block_CS_selective_plot",
        "D2": "rnai_d2_NF_DC",
    }
    clean = lambda s: pd.read_csv(Path("data/behaviour") / f"{sheet2csv[s]}.csv").rename(
        columns=lambda c: c.strip())

    print("=" * 70, "\nBEHAVIOURAL STATISTICS — Python implementation "
          "(cross-check vs R)\n", "=" * 70)

    # ── Fig 2: APL block, DC & NP ────────────────────────────────────────────
    f2 = clean("Fig1 (2)")
    anova_block("Fig 2 — DC (APL block)", f2[f2.Para == "Differential Conditioning"],
                GENO3, "ANOVA F2,33=2.58 p=0.09")
    anova_block("Fig 2 — NP (APL block)", f2[f2.Para == "Negative Patterning"],
                GENO3, "ANOVA F2,45=5.25 p=0.0090; Tukey p=0.025/0.016; t-vs-0 t=1.61 df=15 p=0.13")

    # ── Fig 3: GAD / TBH RNAi (AICc-selected model: Genotype+OdorsTest+Device) ─
    gt = clean("GadTbh")
    gad = gt[gt.Genotype.isin(["CSxGAD_RNAi", "VT43924xGAD_RNAi", "VT43924xCS"])]
    tbh = gt[gt.Genotype.isin(["CSxTBH_RNAi", "VT43924xTBH_RNAi", "VT43924xCS"])]
    anova_block("Fig 3 — GAD-RNAi (simple, for chance tests + Tukey)", gad,
                ["CSxGAD_RNAi", "VT43924xGAD_RNAi", "VT43924xCS"])
    model_ftest(gad, ["Genotype", "OdorsTest", "Device"], "Genotype",
                "Fig 3 — GAD-RNAi (reported covariate model)", "F2,61=20.67 p=1.4e-7")
    anova_block("Fig 3 — TBH-RNAi (simple, for chance tests)", tbh,
                ["CSxTBH_RNAi", "VT43924xTBH_RNAi", "VT43924xCS"])
    model_ftest(tbh, ["Genotype", "OdorsTest", "Device"], "Genotype",
                "Fig 3 — TBH-RNAi (reported covariate model)", "F2,62=2.11 p=0.13")

    # ── Fig 4a: NF 1 vs 5 cycles ─────────────────────────────────────────────
    f3 = clean("Fig3")
    anova_block("Fig 4a — NF 1 cycle", f3[f3.NbCycle == "1 cycle"], GENO3, "ANOVA F2,33=0.037 p=0.96")
    anova_block("Fig 4a — NF 5 cycles", f3[f3.NbCycle == "5 cycles"], GENO3,
                "ANOVA F2,48=7.71 p=0.0012; Tukey p=0.0011/0.025")
    model_ftest(f3, ["Cond", "NbCycle", ("Cond", "NbCycle"), "Exp"], ("Cond", "NbCycle"),
                "Fig 4a — NF Ctrl×repetition interaction (reported model Cond*NbCycle+Exp)",
                "F1,77=6.57 p=0.012")

    # ── Fig 4c: CS+ / CS- selective block ────────────────────────────────────
    f5 = clean("Fig5")
    anova_block("Fig 4c — CS- block", f5[f5.Para == "CS-_Bloc"], GENO3,
                "ANOVA F2,33=6.52 p=0.004; Tukey p=0.03/0.004")
    anova_block("Fig 4c — CS+ block", f5[f5.Para == "CS+_Bloc"], GENO3, "ANOVA F2,33=0.21 p=0.81")
    f32 = clean("Fig3_2")
    model_ftest(f32, ["Cond", "PhaseBloc", ("Cond", "PhaseBloc"), "OdTest", "Exp"],
                ("Cond", "PhaseBloc"),
                "Fig 4c — Ctrl×phase interaction (reported model Cond*PhaseBloc+OdTest+Exp)",
                "F5,67=5.7 p=0.020 (contrast)")

    # ── Fig 5: D2 RNAi (NF) — reported model Cond*NbCycle+Genotype ────────────
    d2 = clean("D2")
    d2nf = d2[d2.Para == "NegativeFeaturing"]
    model_ftest(d2nf, ["Cond", "NbCycle", ("Cond", "NbCycle"), "Genotype"], "NbCycle",
                "Fig 5 — D2 (NF) training effect", "training F1,136=23.3 p=3.6e-6")
    model_ftest(d2nf, ["Cond", "NbCycle", ("Cond", "NbCycle"), "Genotype"], "Genotype",
                "Fig 5 — D2 (NF) genotype effect", "genotype F3,136=0.94 p=0.42")

    # ── Supp Fig 4: PF / PP behaviour ────────────────────────────────────────
    fpp = clean("Fig2")
    anova_block("Supp 4 — PP (APL block)", fpp[fpp.Para == "Positive Patterning"], GENO3,
                "ANOVA F2,38=1.33 p=0.28")
    anova_block("Supp 4 — PF (APL block)", fpp[fpp.Para == "Positive Featuring"], GENO3,
                "ANOVA F2,44=5.37 p=0.008; Tukey p=0.59/0.007")


if __name__ == "__main__":
    main()
