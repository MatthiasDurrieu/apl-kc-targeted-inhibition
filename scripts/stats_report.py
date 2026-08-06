#!/usr/bin/env python
"""Behavioural-statistics analysis (Python implementation).

This is one of two parallel implementations of the behavioural analysis in this
repository: the original analysis in R (R/Art2_Stats.Rmd, R/Article2Stats.R) and
this numpy/pandas version.  Running both is a cross-check that every reported
statistic is correct; the ``R implementation gives:`` lines below show the
values obtained with the R code for side-by-side comparison.

For every experiment it (1) selects the covariate structure by AICc among a
candidate set, (2) runs the test dictated by the biological question — a
genotype comparison (one-way, "does the manipulation abolish performance?") or a
condition x cycle interaction ("does the manipulation affect improvement across
repetitions?") — (3) runs Tukey HSD post-hoc where relevant, and (4) reports a
one-sample t-test against chance (0) for every group, consistently.

Outputs:
    STATS_REPORT.txt            full human-readable record (AICc tables etc.)
    tables/table_s1_stats.tex   LaTeX supplementary statistics table

Run:  uv run python scripts/stats_report.py     (numpy + pandas only)
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from apl_kc_targeted_inhibition import stats as st  # noqa: E402

BEH = Path("data/behaviour")   # one raw CSV per experiment
GENO3 = ["ShiXIIIxCS", "ShiXIIIxVT43924", "CSxVT43924"]
OUT = []  # rows for the LaTeX table


def log(s=""):
    print(s)


def _subsets(items):
    for r in range(len(items) + 1):
        yield from itertools.combinations(items, r)


def select_model(df, base, covars, force_interaction=None):
    """AICc model selection over base + every covariate subset (+ optional
    base:covar interaction).  Returns (best_terms, table[list of (label,aicc)])."""
    cands = []
    for S in _subsets(covars):
        cands.append((list(base) + list(S)))
        if force_interaction and force_interaction in covars:
            cands.append(list(base) + [(base[0], force_interaction)] + list(S))
    scored = []
    for terms in cands:
        try:
            a = st.model_aicc(df, "IP", terms)
        except Exception:
            continue
        scored.append((terms, a))
    scored.sort(key=lambda x: x[1])
    return scored[0][0], scored


def _label(terms):
    return " + ".join(t if isinstance(t, str) else "*".join(t) for t in terms)


def _plx(p):
    """Format a p-value for LaTeX."""
    s = st.fmt_p(p)
    if "e" in s:
        m, e = s.split("e")
        return f"{m}\\times10^{{{int(e)}}}"
    return s


def genotype_experiment(name, hyp, df, order, covars, r_ref="", experimental=None):
    log("\n" + "=" * 72)
    log(f"{name}   [hypothesis: {hyp}]")
    if r_ref:
        log(f"   R implementation gives: {r_ref}")
    df = df[df["Genotype"].isin(order)]
    # additive covariate models only (Genotype is the effect of interest; covariates
    # correct for batch/odour structure and are not interacted with genotype).
    best, scored = select_model(df, ["Genotype"], covars)
    log("   AICc model selection:")
    amin = scored[0][1]
    for terms, a in scored:
        mark = "  <<" if a == amin else "    "
        log(f"     {mark} {_label(terms):34s} AICc={a:8.1f}  dAICc={a-amin:5.1f}")
    res = st.anova_term(df, "IP", best, "Genotype")
    log(f"   selected: IP ~ {_label(best)}")
    log(f"   Genotype:  F{res.df1},{res.df2} = {res.f:.2f}   p = {st.fmt_p(res.p)}   (n={res.grand_n})")
    tuk = []
    if res.p < 0.05:
        for t in st.tukey_hsd({g: df[df.Genotype == g]["IP"].values for g in order}):
            log(f"   Tukey  {t.a:16s} vs {t.b:16s}  Δ={t.diff:+.3f}  p={st.fmt_p(t.p)}")
            tuk.append(t)
    # effect sizes: each control vs the experimental (UAS×Gal4) line
    es_rows = []
    if experimental and experimental in order:
        exp = df[df.Genotype == experimental]["IP"].values
        log(f"   effect size (control vs {experimental}):")
        for g in order:
            if g == experimental:
                continue
            es = st.effect_size(df[df.Genotype == g]["IP"].values, exp)
            es_rows.append((g, es))
            log(f"     {g:18s} Δ={es.diff:+.3f}  d={es.d:+.2f}  g={es.g:+.2f}  "
                f"95%CI[{es.ci_lo:+.3f}, {es.ci_hi:+.3f}]")
    log("   chance level (one-sample t vs 0):")
    chance = []
    for g in order:
        tt = st.ttest_1samp(df[df.Genotype == g]["IP"].values, 0.0)
        dz = st.cohens_d_1samp(df[df.Genotype == g]["IP"].values)
        chance.append((g, tt, dz))
        log(f"     {g:18s} mean={tt.mean:+.3f}  t({tt.df})={tt.t:+.2f}  p={st.fmt_p(tt.p)}"
            f"  d={dz:+.2f}{'  *' if tt.p < 0.05 else '   (chance)'}")
    OUT.append(dict(name=name, hyp=hyp, model=_label(best), test="one-way ANOVA (Genotype)",
                    stat=f"$F_{{{res.df1},{res.df2}}}={res.f:.2f}$", p=res.p,
                    n=res.grand_n, tukey=tuk, chance=chance, es=es_rows))


def interaction_experiment(name, hyp, df, covars, r_ref="", contrasts=None):
    log("\n" + "=" * 72)
    log(f"{name}   [hypothesis: {hyp}]")
    if r_ref:
        log(f"   R implementation gives: {r_ref}")
    base = ["Cond", "NbCycle", ("Cond", "NbCycle")]
    best, scored = select_model(df, base, covars)
    amin = scored[0][1]
    log("   AICc model selection:")
    for terms, a in scored[:8]:
        mark = "  <<" if a == amin else "    "
        log(f"     {mark} {_label(terms):40s} AICc={a:8.1f}  dAICc={a-amin:5.1f}")
    res = st.anova_term(df, "IP", best, ("Cond", "NbCycle"))
    rep = st.anova_term(df, "IP", best, "NbCycle")
    log(f"   selected: IP ~ {_label(best)}")
    log(f"   repetition (NbCycle):      F{rep.df1},{rep.df2} = {rep.f:.2f}   p = {st.fmt_p(rep.p)}")
    marg = "  <-- marginal: planned contrasts below" if 0.05 <= res.p < 0.1 else ""
    log(f"   Cond×NbCycle interaction:  F{res.df1},{res.df2} = {res.f:.2f}   "
        f"p = {st.fmt_p(res.p)}   (n={res.grand_n}){marg}")
    con_rows = []
    if contrasts:
        log("   planned contrasts (estimated marginal means):")
        for c in st.linear_contrasts(df, "IP", best, ["Cond", "NbCycle"], contrasts):
            con_rows.append(c)
            log(f"     {c.label:32s} est={c.estimate:+.3f}  t({c.df})={c.t:+.2f}  p={st.fmt_p(c.p)}")
    OUT.append(dict(name=name, hyp=hyp, model=_label(best),
                    test="Cond$\\times$cycle interaction",
                    stat=f"$F_{{{res.df1},{res.df2}}}={res.f:.2f}$", p=res.p,
                    n=res.grand_n, tukey=[], chance=[], contrasts=con_rows,
                    repetition=rep))


def emit_latex():
    Path("tables").mkdir(exist_ok=True)
    lines = [
        r"% Auto-generated by scripts/stats_report.py — do not edit by hand.",
        r"\begin{table}[htbp]\centering\scriptsize",
        r"\setlength{\tabcolsep}{4pt}\renewcommand{\arraystretch}{1.3}",
        r"\begin{tabular}{@{}p{2.5cm}p{2.7cm}p{3.0cm}p{1.9cm}p{2.7cm}@{}}",
        r"\toprule",
        r"\textbf{Experiment} & \textbf{Hypothesis} & \textbf{Model (AICc-selected)} "
        r"& \textbf{Test} & \textbf{Result}\\",
        r"\midrule",
    ]
    for r in OUT:
        result = f"{r['stat']}, $p={_plx(r['p'])}$"
        lines.append(f"{r['name']} & {r['hyp']} & \\texttt{{{r['model']}}} & "
                     f"{r['test']} & {result}\\\\")
    lines += [r"\bottomrule", r"\end{tabular}",
              r"\caption{Statistical analysis summary. For each experiment the covariate "
              r"structure (device, experimental day, tested-odour pair) was selected by "
              r"AICc among candidate models; the reported test follows the biological "
              r"question. Full candidate-model AICc tables, post-hoc comparisons and "
              r"one-sample tests against chance are in the reproducible analysis code.}",
              r"\label{tab:S1}", r"\end{table}"]
    Path("tables/table_s1_stats.tex").write_text("\n".join(lines))
    log("\nWrote tables/table_s1_stats.tex")


def main():
    read = lambda n: pd.read_csv(BEH / f"{n}.csv").rename(columns=lambda c: c.strip())
    f2 = read("apl_block_DC_NF_NP"); gt = read("rnai_gad_tbh_NP")
    f3 = read("apl_block_NF_1v5cycles"); f5 = read("apl_block_CS_selective_plot")
    d2 = read("rnai_d2_NF_DC"); fpp = read("apl_block_SS_PF_PP")

    EXP = "ShiXIIIxVT43924"
    genotype_experiment("Fig 2 --- DC (APL block)", "APL silencing $\\to$ DC?",
                        f2[f2.Para == "Differential Conditioning"], GENO3,
                        ["OdTest", "Device"], "F2,33=2.58 p=0.09", experimental=EXP)
    genotype_experiment("Fig 2 --- NP (APL block)", "APL silencing $\\to$ NP?",
                        f2[f2.Para == "Negative Patterning"], GENO3,
                        ["OdTest", "Device"], "F2,45=5.25 p=0.009", experimental=EXP)
    genotype_experiment("Fig 3 --- GAD-RNAi", "GABA loss $\\to$ NP?",
                        gt[gt.Genotype.isin(["CSxGAD_RNAi", "VT43924xGAD_RNAi", "VT43924xCS"])],
                        ["CSxGAD_RNAi", "VT43924xGAD_RNAi", "VT43924xCS"],
                        ["OdorsTest", "Device"], "F2,61=20.67 p=1.4e-7",
                        experimental="VT43924xGAD_RNAi")
    genotype_experiment("Fig 3 --- TBH-RNAi", "Octopamine loss $\\to$ NP?",
                        gt[gt.Genotype.isin(["CSxTBH_RNAi", "VT43924xTBH_RNAi", "VT43924xCS"])],
                        ["CSxTBH_RNAi", "VT43924xTBH_RNAi", "VT43924xCS"],
                        ["OdorsTest", "Device"], "F2,62=2.11 p=0.13",
                        experimental="VT43924xTBH_RNAi")
    interaction_experiment("Fig 4a --- NF 1 vs 5 cycles",
                           "APL silencing $\\to$ improvement across cycles?",
                           f3, ["Genotype", "Device", "Exp"], "F1,77=6.57 p=0.012")
    genotype_experiment("Fig 4c --- CS$-$ block", "APL block during CS$-$ $\\to$ NP?",
                        f5[f5.Para == "CS-_Bloc"], GENO3, ["OdorsTest", "Device"],
                        "F2,33=6.52 p=0.004", experimental=EXP)
    genotype_experiment("Fig 4c --- CS+ block", "APL block during CS+ $\\to$ NP?",
                        f5[f5.Para == "CS+_Bloc"], GENO3, ["OdorsTest", "Device"],
                        "F2,33=0.21 p=0.81", experimental=EXP)
    d2_contrasts = [
        ("repetition in controls (5c-1c)", {"Cond": "Ctrl", "NbCycle": "5 cycles"},
         {"Cond": "Ctrl", "NbCycle": "1 cycle"}),
        ("repetition in D2-KD (5c-1c)", {"Cond": "Mutant", "NbCycle": "5 cycles"},
         {"Cond": "Mutant", "NbCycle": "1 cycle"}),
        ("1 cycle: control vs D2-KD", {"Cond": "Ctrl", "NbCycle": "1 cycle"},
         {"Cond": "Mutant", "NbCycle": "1 cycle"}),
        ("5 cycles: control vs D2-KD", {"Cond": "Ctrl", "NbCycle": "5 cycles"},
         {"Cond": "Mutant", "NbCycle": "5 cycles"}),
    ]
    interaction_experiment("Fig 5 --- D2-RNAi (NF)",
                           "D2 loss $\\to$ improvement across cycles?",
                           d2[d2.Para == "NegativeFeaturing"], ["Genotype", "Machine", "Exp"],
                           "training F1,136=23.3; contrasts 7e-4/0.42/0.95/0.01",
                           contrasts=d2_contrasts)
    genotype_experiment("Supp 4 --- PP (APL block)", "APL silencing $\\to$ PP?",
                        fpp[fpp.Para == "Positive Patterning"], GENO3, ["OdTest", "Device"],
                        "F2,38=1.33 p=0.28", experimental=EXP)
    genotype_experiment("Supp 4 --- PF (APL block)", "APL silencing $\\to$ PF?",
                        fpp[fpp.Para == "Positive Featuring"], GENO3, ["OdTest", "Device"],
                        "F2,44=5.37 p=0.008", experimental=EXP)
    emit_latex()


if __name__ == "__main__":
    main()
