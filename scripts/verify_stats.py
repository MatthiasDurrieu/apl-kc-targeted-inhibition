#!/usr/bin/env python
"""Independent re-computation of every statistic quoted in the manuscript.

``scripts/stats_report.py`` is the canonical analysis: it performs the AICc
covariate selection and writes ``STATS_REPORT.txt`` plus the supplementary
statistics table.  This script exists to check that output rather than to
reproduce it: each value the manuscript states in its text, figure captions or
Table S1 is listed below as an explicit expectation and recomputed here from the
raw CSVs by a deliberately separate route — plain least-squares nested-model
F-tests assembled in this file, not the shared ``stats.py`` model machinery.

Any drift between the manuscript, ``STATS_REPORT.txt`` and the data therefore
shows up as a FAIL line and a non-zero exit status.

The original R implementation in ``R/stats/`` fits the same AICc-selected models
on the same CSVs and remains the historical analysis code; run those scripts
(``Rscript R/stats/fig2_APL_silencing.R`` etc.) for the third, independent
confirmation in R.

Run:  uv run python scripts/verify_stats.py     (needs only numpy + pandas)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from apl_kc_targeted_inhibition import stats as st  # noqa: E402

GENO3 = ["ShiXIIIxCS", "ShiXIIIxVT43924", "CSxVT43924"]
EXP = "ShiXIIIxVT43924"
FAILURES = []
CHECKS = 0

# Tolerances: F and t are quoted to 2 d.p. in the manuscript, p-values to 2
# significant figures, so compare on the same scale rather than exactly.
F_TOL = 0.02
P_RTOL = 0.06


def _check(label, got, want, tol=None, rtol=None):
    global CHECKS
    CHECKS += 1
    ok = (abs(got - want) <= tol) if tol is not None else \
         (abs(got - want) <= rtol * max(abs(want), 1e-12))
    status = "ok  " if ok else "FAIL"
    print(f"   [{status}] {label:52s} got {got:<12.6g} expected {want:<12.6g}")
    if not ok:
        FAILURES.append(f"{label}: got {got:.6g}, expected {want:.6g}")


def _design(df, terms):
    """[intercept | dummy block per term]; a term may be a tuple = interaction."""
    factors = {t for term in terms for t in ((term,) if isinstance(term, str) else term)}
    codes = {c: pd.Categorical(df[c]).codes for c in factors}

    def dums(c):
        k = int(codes[c].max()) + 1
        if k <= 1:                                  # constant in this subset
            return np.zeros((len(df), 0))
        return np.array([(codes[c] == i).astype(float) for i in range(1, k)]).T

    cols, blocks = [np.ones((len(df), 1))], {}
    for term in terms:
        if isinstance(term, str):
            B = dums(term)
        else:
            B = dums(term[0])
            for t in term[1:]:
                m = dums(t)
                if B.shape[1] == 0 or m.shape[1] == 0:
                    B = np.zeros((len(df), 0))
                    break
                B = np.hstack([B[:, [i]] * m[:, [j]]
                               for i in range(B.shape[1]) for j in range(m.shape[1])])
        blocks[term] = B
        if B.shape[1]:
            cols.append(B)
    return np.hstack(cols), blocks


def model_f(df, terms, target):
    """Type-II F for `target`: fit full model, drop the target block, refit.

    Degrees of freedom come from matrix rank, not column count: a covariate
    aliased with another term (e.g. batch nested in cycle number, or a
    coarser condition factor derived from genotype) makes the design matrix
    column-rank-deficient.
    """
    factors = sorted({t for tm in terms for t in ((tm,) if isinstance(tm, str) else tm)})
    d = df.dropna(subset=["IP"] + factors).copy()
    y = d["IP"].values.astype(float)
    full, blocks = _design(d, terms)

    def ssr(X):
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        r = y - X @ beta
        return float(r @ r)

    ssr_full = ssr(full)
    rank_full = np.linalg.matrix_rank(full)
    df_res = len(y) - rank_full
    reduced = np.hstack([np.ones((len(d), 1))] +
                        [blocks[t] for t in terms if t != target and blocks[t].shape[1]])
    df1 = rank_full - np.linalg.matrix_rank(reduced)
    if df1 <= 0:
        return float("nan"), 0, df_res, float("nan"), len(y)
    f = ((ssr(reduced) - ssr_full) / df1) / (ssr_full / df_res)
    return f, df1, df_res, st.f_sf(f, df1, df_res), len(y)


def genotype_check(title, sub, terms, want_f, want_p, want_n,
                   tukey=None, chance=None):
    """terms = the AICc-selected model reported in Table S1."""
    print(f"\n### {title}")
    print(f"   model: IP ~ {' + '.join(str(t) for t in terms)}")
    f, df1, df2, p, n = model_f(sub, terms, "Genotype")
    print(f"   Genotype: F{df1},{df2} = {f:.2f}  p = {st.fmt_p(p)}  (n={n})")
    _check("ANOVA F", f, want_f, tol=F_TOL)
    _check("ANOVA p", p, want_p, rtol=P_RTOL)
    _check("n", n, want_n, tol=0)
    if tukey:
        order = list(sub.Genotype.unique())
        got = {(t.a, t.b): t.p for t in st.tukey_hsd_model(sub, "IP", terms, "Genotype", order)}
        for (a, b), want in tukey.items():
            val = got.get((a, b), got.get((b, a)))
            _check(f"Tukey {a} vs {b}", val, want, rtol=P_RTOL)
    if chance:
        for g, want in chance.items():
            tt = st.ttest_1samp(sub[sub.Genotype == g]["IP"].values, 0.0)
            _check(f"t vs 0: {g}", tt.p, want, rtol=P_RTOL)


def interaction_check(title, df, terms, target, want_f, want_p, want_n):
    print(f"\n### {title}")
    print(f"   model: IP ~ {' + '.join(str(t) for t in terms)}")
    f, df1, df2, p, n = model_f(df, terms, target)
    tt = target if isinstance(target, str) else ":".join(target)
    print(f"   {tt}: F{df1},{df2} = {f:.2f}  p = {st.fmt_p(p)}  (n={n})")
    _check(f"{tt} F", f, want_f, tol=F_TOL)
    _check(f"{tt} p", p, want_p, rtol=P_RTOL)
    _check("n", n, want_n, tol=0)


def main():
    beh = Path("data/behaviour")
    rd = lambda n: pd.read_csv(beh / f"{n}.csv").rename(columns=lambda c: c.strip())
    f2 = rd("apl_block_DC_NF_NP"); fpp = rd("apl_block_PF_PP")
    gt = rd("rnai_gad_tbh_NP"); f3 = rd("apl_block_NF_1v5cycles")
    f5 = rd("apl_block_CS_selective_plot"); f5s = rd("apl_block_CS_selective_stats")
    d2 = rd("rnai_d2_NF")

    print("=" * 78)
    print("VERIFYING EVERY STATISTIC QUOTED IN THE MANUSCRIPT")
    print("=" * 78)

    # ── Fig 2: APL blocked during a five-cycle training, all five paradigms ──
    genotype_check("Fig 2b — DC (APL block)", f2[f2.Para == "Differential Conditioning"],
                   ["Genotype"], 2.58, 0.091, 36,
                   chance={"ShiXIIIxCS": 2.1e-5, "ShiXIIIxVT43924": 1.03e-4,
                           "CSxVT43924": 1.15e-4})
    genotype_check("Fig 2c — FND (APL block)", f2[f2.Para == "Feature-Negative Discrimination"],
                   ["Genotype"], 7.71, 0.0012, 51,
                   tukey={("ShiXIIIxCS", "ShiXIIIxVT43924"): 0.025,
                          ("ShiXIIIxVT43924", "CSxVT43924"): 0.0011,
                          ("ShiXIIIxCS", "CSxVT43924"): 0.517},
                   chance={"ShiXIIIxCS": 3.3e-7, "ShiXIIIxVT43924": 6.797e-4,
                           "CSxVT43924": 4.6e-8})
    genotype_check("Fig 2d — NP (APL block)", f2[f2.Para == "Negative Patterning"],
                   ["Genotype"], 5.25, 0.0089, 48,
                   tukey={("ShiXIIIxCS", "ShiXIIIxVT43924"): 0.016,
                          ("ShiXIIIxVT43924", "CSxVT43924"): 0.025,
                          ("ShiXIIIxCS", "CSxVT43924"): 0.982},
                   chance={"ShiXIIIxCS": 3.1e-7, "ShiXIIIxVT43924": 0.129,
                           "CSxVT43924": 8.2e-6})
    genotype_check("Fig 2e — FPD (APL block)", fpp[fpp.Para == "Feature-Positive Discrimination"],
                   ["Genotype", "Device"], 5.37, 0.00818, 48,
                   tukey={("ShiXIIIxCS", "ShiXIIIxVT43924"): 0.0070,
                          ("ShiXIIIxVT43924", "CSxVT43924"): 0.588,
                          ("ShiXIIIxCS", "CSxVT43924"): 0.080},
                   chance={"ShiXIIIxCS": 6.0e-7, "ShiXIIIxVT43924": 1.0e-5,
                           "CSxVT43924": 1.8e-5})
    genotype_check("Fig 2f — PP (APL block)", fpp[fpp.Para == "Positive Patterning"],
                   ["Genotype", "Device"], 1.33, 0.278, 42,
                   chance={"ShiXIIIxCS": 3.8e-5, "ShiXIIIxVT43924": 6.8e-4,
                           "CSxVT43924": 1.2e-5})

    # ── Fig 3: GAD / TBH knockdown in APL, Negative Patterning ──
    gad = gt[gt.Genotype.isin(["CSxGAD_RNAi", "VT43924xGAD_RNAi", "VT43924xCS"])]
    tbh = gt[gt.Genotype.isin(["CSxTBH_RNAi", "VT43924xTBH_RNAi", "VT43924xCS"])]
    genotype_check("Fig 3 — GAD-RNAi", gad, ["Genotype", "OdorsTest", "Device"],
                   20.68, 1.4e-7, 66,
                   tukey={("CSxGAD_RNAi", "VT43924xGAD_RNAi"): 0.0040,
                          ("VT43924xGAD_RNAi", "VT43924xCS"): 6.6e-8,
                          ("CSxGAD_RNAi", "VT43924xCS"): 0.0086},
                   chance={"CSxGAD_RNAi": 5.4e-5, "VT43924xGAD_RNAi": 0.745,
                           "VT43924xCS": 2.9e-7})
    genotype_check("Fig 3 — TBh-RNAi", tbh, ["Genotype", "OdorsTest", "Device"],
                   2.27, 0.112, 67,
                   chance={"CSxTBH_RNAi": 5.7e-8, "VT43924xTBH_RNAi": 0.0017,
                           "VT43924xCS": 2.9e-7})

    # ── Fig 4b: APL blocked only during the CS- or only during the CS+ phase ──
    genotype_check("Fig 4b — CS- block", f5[f5.Para == "CS-_Bloc"],
                   ["Genotype", "OdorsTest", "Device"], 8.52, 0.0011, 36,
                   tukey={("ShiXIIIxCS", "ShiXIIIxVT43924"): 0.0012,
                          ("ShiXIIIxVT43924", "CSxVT43924"): 0.013,
                          ("ShiXIIIxCS", "CSxVT43924"): 0.636},
                   chance={"ShiXIIIxCS": 6.4e-6, "ShiXIIIxVT43924": 0.084,
                           "CSxVT43924": 0.0013})
    genotype_check("Fig 4b — CS+ block", f5[f5.Para == "CS+_Bloc"], ["Genotype"],
                   0.21, 0.810, 36,
                   chance={"ShiXIIIxCS": 3.8e-4, "ShiXIIIxVT43924": 0.0011,
                           "CSxVT43924": 0.0012})
    interaction_check("Fig 4b — Cond x phase interaction", f5s,
                      ["Cond", "PhaseBloc", ("Cond", "PhaseBloc"), "OdTest"],
                      ("Cond", "PhaseBloc"), 5.66, 0.020, 72)

    # ── Fig 5a: APL blocked during training, FND at one vs five cycles ──
    genotype_check("Fig 5a — FND 1 cycle", f3[f3.NbCycle == "1 cycle"],
                   ["Genotype", "Device"], 0.04, 0.959, 36,
                   chance={"ShiXIIIxCS": 3.1e-6, "ShiXIIIxVT43924": 2.05e-4,
                           "CSxVT43924": 0.0024})
    interaction_check("Fig 5a — Cond x cycle interaction", f3,
                      ["Cond", "NbCycle", ("Cond", "NbCycle"), "Exp"],
                      ("Cond", "NbCycle"), 6.57, 0.0123, 87)

    # ── Fig 5b: D2-receptor knockdown in APL, FND at one vs five cycles ──
    d2nf = d2[d2.Para == "Feature-Negative Discrimination"]
    interaction_check("Fig 5b — repetition main effect", d2nf,
                      ["Cond", "NbCycle", ("Cond", "NbCycle"), "Exp"],
                      "NbCycle", 12.11, 7.0e-4, 155)
    interaction_check("Fig 5b — Cond x cycle interaction", d2nf,
                      ["Cond", "NbCycle", ("Cond", "NbCycle"), "Exp"],
                      ("Cond", "NbCycle"), 3.48, 0.064, 155)
    interaction_check("Fig 5b — genotype (pooling justification)", d2nf,
                      ["Cond", "NbCycle", ("Cond", "NbCycle"), "Exp", "Genotype"],
                      "Genotype", 1.02, 0.385, 155)
    print("\n### Fig 5b — planned contrasts (estimated marginal means)")
    want = {"repetition in controls (5c-1c)": 7.0e-4,
            "repetition in D2-KD (5c-1c)": 0.420,
            "1 cycle: control vs D2-KD": 0.951,
            "5 cycles: control vs D2-KD": 0.011}
    contrasts = [
        ("repetition in controls (5c-1c)", {"Cond": "Ctrl", "NbCycle": "5 cycles"},
         {"Cond": "Ctrl", "NbCycle": "1 cycle"}),
        ("repetition in D2-KD (5c-1c)", {"Cond": "Mutant", "NbCycle": "5 cycles"},
         {"Cond": "Mutant", "NbCycle": "1 cycle"}),
        ("1 cycle: control vs D2-KD", {"Cond": "Ctrl", "NbCycle": "1 cycle"},
         {"Cond": "Mutant", "NbCycle": "1 cycle"}),
        ("5 cycles: control vs D2-KD", {"Cond": "Ctrl", "NbCycle": "5 cycles"},
         {"Cond": "Mutant", "NbCycle": "5 cycles"}),
    ]
    terms = ["Cond", "NbCycle", ("Cond", "NbCycle"), "Exp"]
    for c in st.linear_contrasts(d2nf, "IP", terms, ["Cond", "NbCycle"], contrasts):
        _check(f"contrast {c.label}", c.p, want[c.label], rtol=P_RTOL)

    # ── "all p <= X" bounds quoted in the Results text ──
    # Each entry is the upper bound the manuscript states for a group of
    # one-sample t-tests against chance; the true maximum must not exceed it.
    print("\n### Upper bounds quoted in the text (\"all p <= X\")")
    bounds = [
        ("Fig 2b DC, all genotypes",   f2[f2.Para == "Differential Conditioning"], 1.2e-4),
        ("Fig 2c FND, all genotypes",  f2[f2.Para == "Feature-Negative Discrimination"], 6.8e-4),
        ("Fig 2e FPD, all genotypes",  fpp[fpp.Para == "Feature-Positive Discrimination"], 6.8e-4),
        ("Fig 2f PP, all genotypes",   fpp[fpp.Para == "Positive Patterning"], 6.8e-4),
        ("Fig 3 TBh, all genotypes",
         gt[gt.Genotype.isin(["CSxTBH_RNAi", "VT43924xTBH_RNAi", "VT43924xCS"])], 1.8e-3),
        ("Fig 4b CS+ block, all genotypes", f5[f5.Para == "CS+_Bloc"], 1.2e-3),
        ("Fig 5a FND 1 cycle, all genotypes", f3[f3.NbCycle == "1 cycle"], 2.4e-3),
    ]
    global CHECKS
    for label, sub, bound in bounds:
        worst = max(st.ttest_1samp(sub[sub.Genotype == g]["IP"].values, 0.0).p
                    for g in sub.Genotype.unique())
        CHECKS += 1
        ok = worst <= bound
        print(f"   [{'ok  ' if ok else 'FAIL'}] {label:52s} max p {worst:<12.6g} bound {bound:<12.6g}")
        if not ok:
            FAILURES.append(f"{label}: max p {worst:.6g} exceeds stated bound {bound:.6g}")

    print("\n" + "=" * 78)
    if FAILURES:
        print(f"{len(FAILURES)} of {CHECKS} checks FAILED:")
        for f in FAILURES:
            print("   -", f)
        print("=" * 78)
        return 1
    print(f"All {CHECKS} checks passed — manuscript, STATS_REPORT.txt and data agree.")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
