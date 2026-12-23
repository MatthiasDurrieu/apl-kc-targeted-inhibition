#!/usr/bin/env python
"""Score fpr_li.csv (run 5: FP + drive-gated CS+ restoration) with the
fpo_score.py checklist (score() and helpers copied verbatim). Reference
variants L and FPo-_0.1 are taken from fpo_li.csv. Item 10 additionally
solved = Q1 (25th pct) of LI > 0 everywhere (Matthias, 2026-12-22);
paper model A from fp_li.csv / fp_li_silP6.csv for a like-for-like comparison.

Outputs: fpr_scorecard.csv, fpr_counts.csv, fpr_rl.csv (RL medians/IQR c1..c5
and % active KCs to A/B per RL cycle), fpr_active_summary.csv (mean % active
at test per role per cycle, all 5 paradigms and RL).
Run (repo root): uv run --with scipy python scripts/sweep_apl_mechanism/fpr_score.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

OUT = Path(__file__).resolve().parent
PAR = ["DC", "NF", "NP", "PF", "PP"]
LAB = {"NF": "FND", "PF": "FPD"}
ITEMS = ["1", "2", "3", "4", "5D2", "6D2", "7D2", "8", "9", "10"]   # headline (canonical); *D1 = sensitivity rows
REF = ["L", "FPo-_0.1"]
ref = pd.read_csv(OUT / "fpo_li.csv")
paper = pd.concat([pd.read_csv(OUT / "fp_li.csv"), pd.read_csv(OUT / "fp_li_silP6.csv")])
li = pd.concat([paper[paper.variant == "A"], ref[ref.variant.isin(REF)],
                pd.read_csv(OUT / "fpr_li.csv")])
VARS = list(dict.fromkeys(li.variant))

# Item 8 must use the CANONICAL Dop2R KD (d2r_sweep.py, 2026-12-22): the
# APL-dependent CS- rule also acts on CS+ KCs while the CS+ rules are KEPT.
# fpr_li.csv predates that fix -- its "d2kd" is the inverted rule (restoration
# switched off), kept here as "d2kd_invert".  d2kd_li.csv holds the canonical
# KD for the two Supp v2 models only; other variants fall back to their own
# "d2kd" column (flagged in the scorecard).
D2MAP = {"gain": "A", "fp": "FPr_0.1_0.05_G1_1.0"}
_c = pd.read_csv(OUT / "d2kd_li.csv").query("cond == 'd2kd_both'")
_c = _c.assign(variant=_c.model.map(D2MAP), cond="d2kd_canon").drop(columns="model")
li = pd.concat([li, _c[_c.variant.notna()]])
CANON = set(_c.variant.dropna())



def v(var, cond, cyc, par, col="LI"):
    d = li[(li.variant == var) & (li.cond == cond) & (li.cycle == cyc) & (li.paradigm == par)]
    return d.sort_values("fly")[col].to_numpy()


def solved(x):
    return np.percentile(x, 25) > 0   # Matthias 2026-12-22: box (Q1) above zero


def drop(xi, xm):
    mi = np.median(xi)
    return np.median(xi - xm) / mi if mi > 0 else np.nan


# ───────── direction-aware criteria (2026-12-22) ─────────
# Every sub-criterion returns one of three states, by the SAME rule everywhere:
#   pass        the experimental result is reproduced (threshold met);
#   partial     the model moves in the direction the flies move, but falls short
#               of the threshold (or the change is not resolvable);
#   contradicts the model moves OPPOSITE to the experimental result.
# An item's grade is the worst state over its criteria.  This replaces the old
# "k of n sub-criteria passed" count, which could not tell "weaker than the
# flies" from "the other way round than the flies".
STATE = {"pass": 0, "partial": 1, "contradicts": 2}


def grade(states):
    return max(states, key=lambda s: STATE[s])


def _p(d, alt):
    d = np.asarray(d, float)
    return 1.0 if not np.any(d) else wilcoxon(d, alternative=alt).pvalue


def c_solved(x):
    """Flies learn (LI above chance).  Below chance = opposite."""
    if solved(x):
        return "pass"
    return "partial" if np.median(x) >= 0 else "contradicts"


def c_unsolved(x):
    """Flies are at chance.  Solving it is the opposite of the fly result."""
    return "pass" if not solved(x) else "contradicts"


def c_retained(xi, xm, thr=0.15):
    """Flies keep performing after the manipulation / with repetition.
    Falling to chance is the opposite; a resolvable but sub-threshold loss of
    performance is partial."""
    if not solved(xm):
        return "contradicts"
    return "pass" if drop(xi, xm) < thr else "partial"


def c_reduced(xi, xm):
    """The manipulation lowers performance in the flies.  An increase is the
    opposite; a reduction below threshold / not resolvable is partial."""
    if drop(xi, xm) >= 0.15 and _p(xi - xm, "greater") < 0.05:
        return "pass"
    if np.median(xm - xi) > 0 and _p(xi - xm, "less") < 0.05:
        return "contradicts"
    return "partial"


def c_increase(a, b):
    """Flies improve from a to b.  A significant decline is the opposite."""
    if np.median(b - a) > 0 and _p(b - a, "greater") < 0.05:
        return "pass"
    if np.median(b - a) < 0 and _p(b - a, "less") < 0.05:
        return "contradicts"
    return "partial"


def c_flat(a, b):
    """Flies neither gain nor lose from a to b (plateau).  A significant
    decline is the opposite of a plateau."""
    return "contradicts" if (np.median(b - a) < 0 and _p(b - a, "less") < 0.05) else "pass"


def m(x):
    return f"{np.median(x):.0f}"


MINUS = "\u2212"


def pc(d):   # drop fraction -> signed % change in performance ("-14%" = 14% lower)
    if abs(100 * d) < 0.5:
        return "0%"
    return f"{MINUS if d >= 0 else '+'}{abs(100 * d):.0f}%"


def score(var):
    r = {}
    I = lambda c, p: v(var, "intact", c, p)
    # 1 cycle-1 pattern
    st = [c_solved(I(1, p)) for p in ["DC", "NF", "PF", "PP"]]
    r["1"] = (grade(st), " ".join(f"{LAB.get(p,p)}{m(I(1,p))}" for p in PAR),
              f"simple {m(I(1,'DC'))}, FND {m(I(1,'NF'))}\nFPD {m(I(1,'PF'))}, PP {m(I(1,'PP'))}")
    # 2 NP only with repetition
    st = [c_unsolved(I(1, "NP")),   # Q1 criterion (was median < 0.25 * DC median)
          c_solved(I(5, "NP")), c_increase(I(1, "NP"), I(5, "NP"))]
    r["2"] = (grade(st), f"NP {m(I(1,'NP'))}->{m(I(5,'NP'))}",
              f"NP {m(I(1,'NP'))} \u2192 {m(I(5,'NP'))}")
    # 3 FND improves
    st = [c_increase(I(1, "NF"), I(5, "NF"))]
    r["3"] = (grade(st), f"FND {m(I(1,'NF'))}->{m(I(5,'NF'))}",
              f"FND {m(I(1,'NF'))} \u2192 {m(I(5,'NF'))}")
    # 4 DC/FPD/PP stay solved at c5 without decline (c5 >= 0.75 c1)
    st = [c_retained(I(1, p), I(5, p), 0.25) for p in ["DC", "PF", "PP"]]
    r["4"] = (grade(st), " ".join(f"{LAB.get(p,p)}{m(I(1,p))}->{m(I(5,p))}"
                                  for p in ["DC", "PF", "PP"]),
              f"simple {m(I(1,'DC'))}\u2192{m(I(5,'DC'))}, FPD {m(I(1,'PF'))}\u2192{m(I(5,'PF'))}"
              f"\nPP {m(I(1,'PP'))}\u2192{m(I(5,'PP'))}")
    # Two silencing definitions are scored for items 5-7:
    #   D2 (suffix "_P6") = CANONICAL.  APL-dependent plasticity off in the
    #     silenced phase, P_APL unchanged (= 6).  This is the paper's own
    #     definition of APL engagement (STAR Methods: "APL's divisive inhibition
    #     is identical during CS+ and CS-; the CS+/CS- asymmetry is carried
    #     entirely by which plasticity rules apply ... and not by a graded change
    #     in the strength of the sparse-coding inhibition"), and Fig. S2's note
    #     that sparse coding stays engaged at test "as in the training-restricted
    #     APL silencing used in the behavioral experiments".
    #   D1 (no suffix) = SENSITIVITY CHECK only.  Additionally lowers P_APL to
    #     5.5 in the silenced phase.  That convention belongs to the
    #     opposing-traces refutation (Figs. S4/S5), the only model in which
    #     P_APL is the sole handle on APL.  Applied to the paper's model it is a
    #     different manipulation, and it is refuted by the control paradigms:
    #     it alone drops DC at c5 by 43% (Fig. 2b: DC unaffected) and one-cycle
    #     FND by 94% when applied to the CS+ phase only (Fig. 2c: one-cycle FND
    #     spared).  Verified 2026-12-22 by decomposition on model A: P_APL
    #     6->5.5 during training alone = FND c1 -110%, plasticity-off alone
    #     = -13%.  D1 rows are kept for transparency but MUST NOT be collapsed
    #     into the headline grade.
    for D, suf in (("D2", "_P6"), ("D1", "")):
        # 5 whole-training silencing, 5 cycles
        S = lambda p: v(var, "sil_all" + suf, 5, p)
        st = [c_retained(I(5, "DC"), S("DC")), c_retained(I(5, "PP"), S("PP")),
              c_solved(S("PF")), c_reduced(I(5, "NF"), S("NF")), c_solved(S("NF")),
              c_unsolved(S("NP"))]
        r["5" + D] = (grade(st), "drop% " + " ".join(
            f"{LAB.get(p,p)}{100*drop(I(5,p),S(p)):.0f}" for p in PAR) + f"; NPsil {m(S('NP'))}",
            f"FND {pc(drop(I(5,'NF'),S('NF')))}, NP {'lost' if not solved(S('NP')) else 'kept'}"
            f"\nsimple {pc(drop(I(5,'DC'),S('DC')))}, FPD {pc(drop(I(5,'PF'),S('PF')))}")
        # 6 phase-specific NP
        sm, sp = v(var, "sil_minus" + suf, 5, "NP"), v(var, "sil_plus" + suf, 5, "NP")
        st = [c_unsolved(sm), c_solved(sp)]
        r["6" + D] = (grade(st), f"NP CS-sil {m(sm)}, CS+sil {m(sp)} (int {m(I(5,'NP'))})",
                      f"CS\u2212 silenced: NP {m(sm)}\nCS+ silenced: NP {m(sp)}")
        # 7 FND 1 vs 5 under silencing
        s1, s5 = v(var, "sil_all" + suf, 1, "NF"), v(var, "sil_all" + suf, 5, "NF")
        st = [c_retained(I(1, "NF"), s1), c_reduced(I(5, "NF"), s5)]
        r["7" + D] = (grade(st), f"drop c1 {100*drop(I(1,'NF'),s1):.0f}%, c5 {100*drop(I(5,'NF'),s5):.0f}%",
                      f"1 cycle {pc(drop(I(1,'NF'),s1))}\n5 cycles {pc(drop(I(5,'NF'),s5))}")
    # 8 D2 KD: c1 FND spared, repetition gain abolished (flat, above chance)
    kc = "d2kd_canon" if var in CANON else "d2kd"
    k1, k5 = v(var, kc, 1, "NF"), v(var, kc, 5, "NF")
    gi, gk = np.median(I(5, "NF") - I(1, "NF")), np.median(k5 - k1)
    st = [c_retained(I(1, "NF"), k1), c_reduced(I(5, "NF"), k5), c_flat(k1, k5)]
    r["8"] = (grade(st),
              f"KD FND {m(k1)}->{m(k5)}, gain {gk:.0f} vs {gi:.0f}"
              + ("" if kc == "d2kd_canon" else " [inverted KD]"),
              f"KD FND {m(k1)} \u2192 {m(k5)}\ngain {gk:+.0f} vs {gi:+.0f} intact")
    # 9 NP: CS- (AB) choice score rises across cycles = less avoidance of AB
    a1, a5 = v(var, "intact", 1, "NP", "CSm"), v(var, "intact", 5, "NP", "CSm")
    r["9"] = (grade([c_increase(a1, a5)]), f"AB score {m(a1)}->{m(a5)}",
              f"AB score {m(a1)} \u2192 {m(a5)}")
    # 10 reversal solved by cycle 5
    r["10"] = (grade([c_solved(I(5, "RL"))]), f"RL {m(I(1,'RL'))}->{m(I(5,'RL'))}",
               f"LI {m(I(1,'RL'))} \u2192 {m(I(5,'RL'))}")
    return r


DEFN = {"D1": "sensitivity only: plasticity off + P_APL 5.5 (NOT paper-consistent)",
        "D2": "canonical: plasticity off, P_APL = 6 (STAR Methods)"}
rows = []
for var in VARS:
    for item, (g, num, tile) in score(var).items():
        rows.append((item, var, g, num, tile.replace("-", MINUS), DEFN.get(item[1:], "")))
sc = pd.DataFrame(rows, columns=["item", "variant", "grade", "numbers", "tile", "definition"])
sc.to_csv(OUT / "fpr_scorecard.csv", index=False)

# Headline counts use the CANONICAL silencing definition (D2); the D1 rows are a
# sensitivity check and are counted separately in fpr_counts_D1.csv.
s13 = sc[~sc.item.str.endswith("D1")]
sc[~sc.item.str.endswith("D2")].groupby("variant").grade.value_counts().unstack(
    fill_value=0).reindex(VARS).fillna(0).astype(int).to_csv(OUT / "fpr_counts_D1.csv")
cnt = s13.groupby("variant").grade.value_counts().unstack(fill_value=0).reindex(VARS).fillna(0).astype(int)
for g in ("pass", "partial", "contradicts"):
    if g not in cnt: cnt[g] = 0
cnt = cnt[["pass", "partial", "contradicts"]]
cnt["score"] = cnt["pass"] + 0.5 * cnt["partial"]
cnt["fails"] = s13[s13.grade != "pass"].groupby("variant").item.agg(" ".join).reindex(VARS)
cnt.to_csv(OUT / "fpr_counts.csv")
print(cnt.sort_values(["score", "pass"], ascending=False, kind="stable").to_string())

# RL trajectories + % active to A (role CS-) / B (role CS+) during reversal
act = pd.concat([pd.read_csv(OUT / "fp_active.csv").query("variant == 'A'"),
                 pd.read_csv(OUT / "fpo_active.csv").query("variant in @REF"),
                 pd.read_csv(OUT / "fpr_active.csv")])
rl = []
for var in VARS:
    for c in range(1, 6):
        x = v(var, "intact", c, "RL")
        a = act[(act.variant == var) & (act.paradigm == "RL") & (act.cycle == c)]
        rl.append((var, c, np.median(x), np.percentile(x, 25), np.percentile(x, 75),
                   100 * a[a.role == "CS-"].frac_active.mean(),
                   100 * a[a.role == "CS+"].frac_active.mean()))
pd.DataFrame(rl, columns=["variant", "cycle", "RL_median", "RL_q25", "RL_q75",
                          "pct_active_A", "pct_active_B"]).round(2).to_csv(OUT / "fpr_rl.csv", index=False)

a5 = act[act.paradigm.isin(PAR)].groupby(["variant", "role", "cycle"]).frac_active.mean() * 100
ar = act[act.paradigm == "RL"].groupby(["variant", "role", "cycle"]).frac_active.mean() * 100
asum = pd.concat({"5par": a5, "RL": ar}, names=["set"]).round(2).unstack(["set", "role", "cycle"])
asum.loc[VARS].to_csv(OUT / "fpr_active_summary.csv")

q = []
for var in VARS:
    for par in ("RL", "NP"):
        for c in (1, 5):
            x = v(var, "intact", c, par)
            q.append((var, par, c, *np.percentile(x, [25, 50, 75])))
pd.DataFrame(q, columns=["variant", "paradigm", "cycle", "Q1", "median", "Q3"]).round(1).to_csv(
    OUT / "fpr_quartiles.csv", index=False)
