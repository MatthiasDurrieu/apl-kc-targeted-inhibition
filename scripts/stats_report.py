#!/usr/bin/env python
"""Behavioural-statistics analysis (Python implementation).

This is the canonical implementation of the behavioural analysis: every
statistic quoted in the manuscript is produced here.  A parallel implementation
in R (``R/stats/``) fits the same AICc-selected models and is retained as the
original analysis code; ``scripts/verify_stats.py`` runs the two side by side.

For every experiment it (1) selects the covariate structure by AICc among a
candidate set, (2) runs the test dictated by the biological question — a
genotype comparison (one-way, "does the manipulation abolish performance?") or a
condition x cycle interaction ("does the manipulation affect improvement across
repetitions?") — (3) runs Tukey HSD post-hoc where relevant, and (4) reports a
one-sample t-test against chance (0) for every group, consistently.

Figure/panel labels below follow the final manuscript numbering:
    Fig 2b-f  APL block across the five paradigms (DC, FND, NP, FPD, PP)
    Fig 3     GAD / TBH RNAi in APL, Negative Patterning
    Fig 4b    APL block restricted to the CS+ or the CS- phase
    Fig 5a    APL block, FND at one vs five cycles
    Fig 5b    D2-receptor RNAi in APL, FND at one vs five cycles

Outputs:
    STATS_REPORT.txt            full human-readable record (AICc tables etc.)
    tables/table_s1_stats.tex   LaTeX supplementary statistics table
    tables/table_s1_stats_cb.tex  same, Current Biology figure numbering
    STATS_REPORT.csv            long-format machine-readable statistics table
                                (exact p-values, df, n, effect sizes, CIs —
                                 one row per reported test/comparison)

Run:  uv run python scripts/stats_report.py     (numpy + pandas only)
"""
import itertools
import math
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
    # Round before sorting so near-ties (indistinguishable at the reported
    # precision, but not bit-identical due to BLAS floating-point jitter
    # across runs/threads) always resolve the same way; the model label is
    # a stable secondary key so the display order of tied candidates never
    # depends on run-to-run numerical noise.
    scored.sort(key=lambda x: (round(x[1], 6), _label(x[0])))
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
        for t in st.tukey_hsd_model(df, "IP", best, "Genotype", order):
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
                    stat=f"$F_{{{res.df1},{res.df2}}}={res.f:.2f}$", f=res.f,
                    df1=res.df1, df2=res.df2, p=res.p,
                    n=res.grand_n, tukey=tuk, chance=chance, es=es_rows))


def interaction_experiment(name, hyp, df, covars, r_ref="", contrasts=None,
                           factor2="NbCycle", test_label=None, nuisance=None):
    """Cond x factor2 interaction (factor2 = NbCycle for repetition experiments,
    PhaseBloc for the CS+/CS- phase experiment).

    ``nuisance`` names a factor that is not part of the reported effect but whose
    absence of an effect justifies pooling (Genotype, for the D2 experiment): it
    is added to the selected model and tested, but the reported interaction comes
    from the AICc-selected model itself.
    """
    log("\n" + "=" * 72)
    log(f"{name}   [hypothesis: {hyp}]")
    if r_ref:
        log(f"   R implementation gives: {r_ref}")
    base = ["Cond", factor2, ("Cond", factor2)]
    best, scored = select_model(df, base, covars)
    amin = scored[0][1]
    log("   AICc model selection:")
    for terms, a in scored[:8]:
        mark = "  <<" if a == amin else "    "
        log(f"     {mark} {_label(terms):40s} AICc={a:8.1f}  dAICc={a-amin:5.1f}")
    res = st.anova_term(df, "IP", best, ("Cond", factor2))
    rep = st.anova_term(df, "IP", best, factor2)
    log(f"   selected: IP ~ {_label(best)}")
    if rep.df1 == 0:
        log(f"   main effect ({factor2}):      not estimable (aliased with a "
            f"covariate in the selected model)")
    else:
        log(f"   main effect ({factor2}):      F{rep.df1},{rep.df2} = {rep.f:.2f}   "
            f"p = {st.fmt_p(rep.p)}")
    marg = "  <-- marginal: planned contrasts below" if 0.05 <= res.p < 0.1 else ""
    log(f"   Cond×{factor2} interaction:  F{res.df1},{res.df2} = {res.f:.2f}   "
        f"p = {st.fmt_p(res.p)}   (n={res.grand_n}){marg}")
    nui = None
    if nuisance:
        nterms = list(best) + [nuisance]
        nui = st.anova_term(df, "IP", nterms, nuisance)
        log(f"   {nuisance} (added to the selected model, tested to justify pooling):"
            f"  F{nui.df1},{nui.df2} = {nui.f:.2f}   p = {st.fmt_p(nui.p)}"
            f"   [{df[nuisance].nunique()} levels]")
    con_rows = []
    if contrasts:
        log("   planned contrasts (estimated marginal means):")
        for c in st.linear_contrasts(df, "IP", best, ["Cond", factor2], contrasts):
            con_rows.append(c)
            log(f"     {c.label:32s} est={c.estimate:+.3f}  t({c.df})={c.t:+.2f}  p={st.fmt_p(c.p)}")
    OUT.append(dict(name=name, hyp=hyp, model=_label(best),
                    test=test_label or f"Cond$\\times${factor2} interaction",
                    stat=f"$F_{{{res.df1},{res.df2}}}={res.f:.2f}$", f=res.f,
                    df1=res.df1, df2=res.df2, p=res.p,
                    n=res.grand_n, tukey=[], chance=[], contrasts=con_rows,
                    repetition=rep, nuisance=nui))


def cb_rows(rows):
    """Current Biology numbering: old Fig 5a (APL block, FND 1 vs 5 cycles) is
    Fig 2c there and old Fig 5b is Fig 5. The eLife "Fig 2c --- FND (APL block)"
    row is the same test on the same flies as "Fig 5a --- FND 5 cycles", so it
    is dropped and the three FND rows follow Fig 2b."""
    keep = [dict(r) for r in rows if r["name"] != "Fig 2c --- FND (APL block)"]
    fnd = [r for r in keep if r["name"].startswith("Fig 5a")]
    for r in fnd:
        r["name"] = r["name"].replace("Fig 5a", "Fig 2c")
    out = []
    for r in keep:
        if r in fnd:
            continue
        if r["name"].startswith("Fig 5b"):
            r["name"] = r["name"].replace("Fig 5b", "Fig 5")
        out.append(r)
        if r["name"].startswith("Fig 2b"):
            out.extend(fnd)
    return out


# Readable names for the R/data column names in the "Model" column of Table S1
# (display only; the fitted models are unchanged).
_TERM_NAMES = {
    "Genotype": "Genotype", "OdorsTest": "Odour pair", "OdTest": "Odour pair",
    "Device": "Device", "Machine": "Device", "Exp": "Batch",
    "NbCycle": "Cycles", "PhaseBloc": "Phase", "Cond": "Group",
}


def _latex_model(label):
    return " + ".join(r"\,$\times$\,".join(_TERM_NAMES.get(t, t) for t in term.split("*"))
                      for term in label.split(" + "))


def emit_latex(rows=None, path="tables/table_s1_stats.tex"):
    rows = OUT if rows is None else rows
    Path("tables").mkdir(exist_ok=True)
    lines = [
        r"% Auto-generated by scripts/stats_report.py — do not edit by hand.",
        r"\begin{table}[!htbp]\centering\scriptsize",
        r"\setlength{\tabcolsep}{4pt}\renewcommand{\arraystretch}{1.3}",
        r"% column spec written out longhand (not via \newcolumntype) because"
        r" Pandoc's LaTeX reader -- used by Overleaf's/local Word export -- can't"
        r" parse table column specs that reference a \newcolumntype macro.",
        r"% needs \usepackage{array} for the >{\raggedright...} column type.",
        r"\begin{tabular}{@{}"
        r">{\raggedright\arraybackslash}p{2.35cm}"
        r">{\raggedright\arraybackslash}p{2.45cm}"
        r">{\raggedright\arraybackslash}p{2.95cm}"
        r">{\raggedright\arraybackslash}p{1.75cm}"
        r"r "
        r">{\raggedright\arraybackslash}p{2.35cm}@{}}",
        r"\toprule",
        r"\textbf{Experiment} & \textbf{Hypothesis} & \textbf{Model (AICc-selected)} "
        r"& \textbf{Test} & \textbf{$n$} & \textbf{Result}\\",
        r"\midrule",
    ]
    for r in rows:
        result = f"{r['stat']}, $p={_plx(r['p'])}$"
        lines.append(f"{r['name']} & {r['hyp']} & {_latex_model(r['model'])} & "
                     f"{r['test'].replace('Cond$', 'Group$')} & {r['n']} & {result}\\\\")
    lines += [r"\bottomrule", r"\end{tabular}",
              r"\caption{Statistical analysis summary. For each experiment the covariate "
              r"structure (conditioning device, experimental batch, tested odour pair) was "
              r"selected by AICc among a candidate set, and the reported test follows the "
              r"biological question: a one-way comparison of genotypes where the question "
              r"is whether a manipulation abolishes performance, and a "
              r"condition\,$\times$\,factor interaction where it is whether a manipulation "
              r"affects the change in performance. Model terms: Group, manipulated "
              r"genotype vs.\ pooled controls; Cycles, 1 vs.\ 5 training cycles; Phase, "
              r"APL silenced during CS+ vs.\ CS$-$ presentation; Odour pair, odour pair "
              r"tested; Device, conditioning device; Batch, experimental batch (flies "
              r"tested in the same session); $\times$, interaction. $n$ is the number of relative "
              r"performance indices entering the model. The full candidate-model AICc "
              r"tables, all Tukey HSD post-hoc comparisons, all one-sample $t$-tests "
              r"against chance, the planned contrasts and the standardized effect sizes "
              r"with bootstrap confidence intervals are given in \texttt{STATS\_REPORT.txt} "
              r"in the accompanying repository (see Data and code availability).}",
              r"\label{tab:S1}", r"\end{table}"]
    Path(path).write_text("\n".join(lines))
    log(f"\nWrote {path}")


CSV_FIELDS = [
    "figure", "hypothesis", "model", "row_type", "comparison", "test",
    "statistic_name", "statistic_value", "df1", "df2", "n", "p_value",
    "mean", "effect_size_type", "effect_size_value", "ci_low", "ci_high",
]


def emit_stats_csv():
    """Long-format, machine-readable statistics table: one row per reported
    test/comparison (main effect, Tukey pairwise comparison, one-sample test
    against chance, planned contrast, or bootstrap effect size), with exact
    (unrounded) p-values, degrees of freedom, sample sizes and effect sizes —
    the level of detail requested by journal statistical-reporting checklists
    (e.g. Nature's), and a superset of what STATS_REPORT.txt/table_s1_stats.tex
    round for display.
    """
    import csv as _csv

    def num(x):
        """Full-precision plain-float repr (avoids numpy's np.float64(...) repr)."""
        return repr(float(x))

    rows = []

    def add(**kw):
        rows.append({f: kw.get(f, "") for f in CSV_FIELDS})

    for r in OUT:
        common = dict(figure=r["name"], hypothesis=r["hyp"], model=r["model"])
        add(**common, row_type="main_effect", comparison="Genotype/interaction",
            test=r["test"], statistic_name="F", statistic_value=num(r["f"]),
            df1=r["df1"], df2=r["df2"], n=r["n"], p_value=num(r["p"]))
        for t in r.get("tukey") or []:
            add(**common, row_type="posthoc_tukey", comparison=f"{t.a} vs {t.b}",
                test="Tukey HSD", statistic_name="diff", statistic_value=num(t.diff),
                p_value=num(t.p))
        for g, tt, dz in r.get("chance") or []:
            add(**common, row_type="chance_one_sample", comparison=g,
                test="one-sample t-test vs 0", statistic_name="t", statistic_value=num(tt.t),
                df1=tt.df, n=tt.n, p_value=num(tt.p), mean=num(tt.mean),
                effect_size_type="Cohen_d_1samp", effect_size_value=num(dz))
        for g, es in r.get("es") or []:
            add(**common, row_type="effect_size", comparison=f"{g} vs experimental",
                test="bootstrap effect size", statistic_name="mean_diff",
                statistic_value=num(es.diff), effect_size_type="Cohens_d",
                effect_size_value=num(es.d), ci_low=num(es.ci_lo), ci_high=num(es.ci_hi))
            add(**common, row_type="effect_size", comparison=f"{g} vs experimental",
                test="bootstrap effect size", statistic_name="mean_diff",
                statistic_value=num(es.diff), effect_size_type="Hedges_g",
                effect_size_value=num(es.g), ci_low=num(es.ci_lo), ci_high=num(es.ci_hi))
        rep = r.get("repetition")
        if rep is not None and not math.isnan(rep.f):
            add(**common, row_type="repetition_main_effect", comparison="repetition factor",
                test="main effect (repetition factor)", statistic_name="F",
                statistic_value=num(rep.f), df1=rep.df1, df2=rep.df2, n=rep.grand_n,
                p_value=num(rep.p))
        nui = r.get("nuisance")
        if nui is not None:
            add(**common, row_type="nuisance_check", comparison="Genotype (added to selected model)",
                test="F-test", statistic_name="F", statistic_value=num(nui.f),
                df1=nui.df1, df2=nui.df2, n=nui.grand_n, p_value=num(nui.p))
        for c in r.get("contrasts") or []:
            add(**common, row_type="planned_contrast", comparison=c.label,
                test="planned contrast (estimated marginal means)", statistic_name="t",
                statistic_value=num(c.t), df1=c.df, n=r["n"], p_value=num(c.p),
                mean=num(c.estimate))

    with open("STATS_REPORT.csv", "w", newline="") as fh:
        w = _csv.DictWriter(fh, fieldnames=CSV_FIELDS)
        w.writeheader()
        w.writerows(rows)
    log("Wrote STATS_REPORT.csv")


def main():
    read = lambda n: pd.read_csv(BEH / f"{n}.csv").rename(columns=lambda c: c.strip())
    f2 = read("apl_block_DC_NF_NP"); gt = read("rnai_gad_tbh_NP")
    f3 = read("apl_block_NF_1v5cycles"); f5 = read("apl_block_CS_selective_plot")
    f5s = read("apl_block_CS_selective_stats")
    d2 = read("rnai_d2_NF"); fpp = read("apl_block_PF_PP")

    EXP = "ShiXIIIxVT43924"

    # ---- Fig 2: APL blocked throughout a five-cycle training, all five paradigms ----
    genotype_experiment("Fig 2b --- DC (APL block)", "APL silencing $\\to$ DC?",
                        f2[f2.Para == "Differential Conditioning"], GENO3,
                        ["OdTest", "Device"], experimental=EXP)
    genotype_experiment("Fig 2c --- FND (APL block)", "APL silencing $\\to$ FND?",
                        f2[f2.Para == "Feature-Negative Discrimination"], GENO3,
                        ["OdTest", "Device"], experimental=EXP)
    genotype_experiment("Fig 2d --- NP (APL block)", "APL silencing $\\to$ NP?",
                        f2[f2.Para == "Negative Patterning"], GENO3,
                        ["OdTest", "Device"], experimental=EXP)
    genotype_experiment("Fig 2e --- FPD (APL block)", "APL silencing $\\to$ FPD?",
                        fpp[fpp.Para == "Feature-Positive Discrimination"], GENO3, ["OdTest", "Device"],
                        experimental=EXP)
    genotype_experiment("Fig 2f --- PP (APL block)", "APL silencing $\\to$ PP?",
                        fpp[fpp.Para == "Positive Patterning"], GENO3, ["OdTest", "Device"],
                        experimental=EXP)

    # ---- Fig 3: GAD / TBH knockdown in APL, Negative Patterning ----
    genotype_experiment("Fig 3 --- GAD-RNAi", "GABA loss $\\to$ NP?",
                        gt[gt.Genotype.isin(["CSxGAD_RNAi", "VT43924xGAD_RNAi", "VT43924xCS"])],
                        ["CSxGAD_RNAi", "VT43924xGAD_RNAi", "VT43924xCS"],
                        ["OdorsTest", "Device"], experimental="VT43924xGAD_RNAi")
    genotype_experiment("Fig 3 --- T$\\beta$h-RNAi", "Octopamine loss $\\to$ NP?",
                        gt[gt.Genotype.isin(["CSxTBH_RNAi", "VT43924xTBH_RNAi", "VT43924xCS"])],
                        ["CSxTBH_RNAi", "VT43924xTBH_RNAi", "VT43924xCS"],
                        ["OdorsTest", "Device"], experimental="VT43924xTBH_RNAi")

    # ---- Fig 4b: APL blocked only during the CS- or only during the CS+ phase ----
    genotype_experiment("Fig 4b --- CS$-$ block", "APL block during CS$-$ $\\to$ NP?",
                        f5[f5.Para == "CS-_Bloc"], GENO3, ["OdorsTest", "Device"],
                        experimental=EXP)
    genotype_experiment("Fig 4b --- CS+ block", "APL block during CS+ $\\to$ NP?",
                        f5[f5.Para == "CS+_Bloc"], GENO3, ["OdorsTest", "Device"],
                        experimental=EXP)
    interaction_experiment("Fig 4b --- CS$-$ vs CS+ phase",
                           "Does the phase of APL block matter?",
                           f5s, ["OdTest", "Device", "Exp"], factor2="PhaseBloc",
                           test_label="Cond$\\times$phase interaction")

    # ---- Fig 5a: APL blocked during training, FND at one vs five cycles ----
    genotype_experiment("Fig 5a --- FND 1 cycle", "APL silencing $\\to$ one-cycle FND?",
                        f3[f3.NbCycle == "1 cycle"], GENO3, ["OdTest", "Device"],
                        experimental=EXP)
    # 5-cycle groups are the same flies as Fig 2c; listed here so the 5a brackets have an entry
    genotype_experiment("Fig 5a --- FND 5 cycles", "APL silencing $\\to$ five-cycle FND?",
                        f3[f3.NbCycle == "5 cycles"], GENO3, ["OdTest", "Device"],
                        experimental=EXP)
    interaction_experiment("Fig 5a --- FND 1 vs 5 cycles",
                           "APL silencing $\\to$ improvement across cycles?",
                           f3, ["Genotype", "Device", "Exp"],
                           test_label="Cond$\\times$cycle interaction")

    # ---- Fig 5b: D2-receptor knockdown in APL, FND at one vs five cycles ----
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
    interaction_experiment("Fig 5b --- D2-RNAi (FND)",
                           "D2 loss $\\to$ improvement across cycles?",
                           d2[d2.Para == "Feature-Negative Discrimination"], ["Genotype", "Machine", "Exp"],
                           contrasts=d2_contrasts, nuisance="Genotype",
                           test_label="Cond$\\times$cycle interaction")
    emit_latex()
    emit_latex(cb_rows(OUT), "tables/table_s1_stats_cb.tex")  # CB version (paper main branch)
    emit_stats_csv()


if __name__ == "__main__":
    main()
