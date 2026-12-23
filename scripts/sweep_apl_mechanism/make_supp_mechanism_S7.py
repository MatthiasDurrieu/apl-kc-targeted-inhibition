#!/usr/bin/env python
"""Supplementary figure S7 (single figure, three panels):
KC gain modulation vs KC firing probability modulation.

Models (same 100 flies / seeds / 5 cycles everywhere)
  "KC gain modulation"               = paper model A (fp_li.csv, fp_li_silP6.csv)
  "KC firing probability modulation" = FPr_0.1_0.05_G1_1.0 (Run 5, fpr_*.csv)

Panels
  a  LI per training cycle (viridis boxplots), 6 paradigms, one row per model
     -- both mechanisms reproduce the behavioural repertoire
  b  Dop2R knockdown, FND at cycles 1 and 5, both models, intact vs KD, using
     the CANONICAL knockdown (d2kd_li.csv cond "d2kd_both": the APL-dependent
     CS- rule also acts on CS+ KCs, CS+ rules kept).  No significance marks:
     these are 100 simulated flies, so p-values carry no information; medians,
     quartiles and the drop fraction go to the stats CSV.
  c  % active KCs at test, CS+ / CS-, per cycle, intact only (per fly: mean
     over the 5 discrimination paradigms) -- the testable prediction

The item-by-item grading of both mechanisms against the literature and our data
lives in fpr_score.py / fpr_scorecard.csv (provenance for the claims made in
the text); it is no longer plotted here.

Run (repo root): uv run --with scipy --with pandas python \
  scripts/sweep_apl_mechanism/make_supp_mechanism_S7.py
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.lines import Line2D

from apl_kc_targeted_inhibition.figures import _viridis_palette

plt.rcParams.update({"font.family": "Arial", "svg.fonttype": "none", "pdf.fonttype": 42})
FS = dict(tick=6.5, label=7, title=7, star=8, legend=6.5, panel=9)
LW = 0.8
OUT = Path(__file__).resolve().parent
PAR6 = ["DC", "NF", "NP", "PF", "PP", "RL"]   # Fig 1c order
PAR5 = ["DC", "NF", "NP", "PF", "PP"]
# paradigm labels as in Fig 1c / Fig S1 (abbreviations defined in the main text)
PARLAB = {"DC": "DC", "NF": "FND", "PF": "FPD", "PP": "PP", "NP": "NP", "RL": "Reversal"}
CYC = [str(c) for c in range(1, 6)]
PAL = _viridis_palette(CYC)
C_INT, C_MAN = "#222222", "#e07b5f"
W, H = 6.85, 6.45

GAIN, FP = "KC gain modulation", "KC firing probability modulation"
MODELS = [("A", "fp", "gain", GAIN), ("FPr_0.1_0.05_G1_1.0", "fpr", "fp", FP)]
WRAP = {GAIN: "KC gain\nmodulation", FP: "KC firing probability\nmodulation"}
WRAP3 = {GAIN: "KC gain\nmodulation", FP: "KC firing\nprobability\nmodulation"}


def _read(stem):
    """Trimmed paper-variant copy (committed) if present, else the full grid."""
    f = OUT / f"{stem}_paper.csv"
    return pd.read_csv(f if f.exists() else OUT / f"{stem}.csv")


li = {"fp": pd.concat([_read("fp_li"), _read("fp_li_silP6")]),
      "fpr": _read("fpr_li")}
li = {k: v[v.variant.isin([m[0] for m in MODELS])] for k, v in li.items()}
# canonical Dop2R KD + the matching intact runs (verified identical to fp/fpr)
d2 = pd.read_csv(OUT / "d2kd_li.csv")
d2act = pd.read_csv(OUT / "d2kd_active.csv")
STATS = []


def sel(src, var, cond, cyc=None, par=None):
    d = li[src]
    d = d[(d.variant == var) & (d.cond == cond)]
    if cyc is not None:
        d = d[d.cycle == cyc]
    if par is not None:
        d = d[d.paradigm == par]
    return d.sort_values("fly")


def kd(mod, cond, cyc, par="NF"):
    d = d2[(d2.model == mod) & (d2.cond == cond) & (d2.cycle == cyc) & (d2.paradigm == par)]
    return d.sort_values("fly").LI.to_numpy()


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_linewidth(LW)
    ax.tick_params(labelsize=FS["tick"], width=LW, length=2.5, pad=1.5)
    ax.yaxis.label.set_size(FS["label"])
    ax.xaxis.label.set_size(FS["label"])


def box(ax, **kw):
    sns.boxplot(ax=ax, fill=False, fliersize=0, linewidth=1.0, gap=0.1, legend=False, **kw)


def whisk(x):
    x = np.asarray(x)
    q1, q3 = np.percentile(x, [25, 75])
    i = q3 - q1
    return x[x >= q1 - 1.5 * i].min(), x[x <= q3 + 1.5 * i].max()


def check_whiskers(ax, groups, name):
    lo, hi = ax.get_ylim()
    for g in groups:
        a, b = whisk(g)
        if a < lo or b > hi:
            print(f"  CAP {name}: whisker {a:.1f}..{b:.1f} outside {lo:.0f}..{hi:.0f}")


def zero(ax):
    ax.axhline(0, color="red", linestyle=":", linewidth=1.3, zorder=0)


def plabel(fig, ax, lab, dx=0.42, dy=0.0):
    p = ax.get_position()
    fig.text(p.x0 - dx / W, p.y1 + dy, lab, fontsize=FS["panel"], fontweight="bold",
             va="bottom", ha="left")


def cyc_legend(fig, y, x=0.0):
    h = [Line2D([], [], color=PAL[c], lw=1.6) for c in CYC]
    return fig.legend(h, CYC, title="Training cycles", ncol=len(CYC), loc="upper left",
                      bbox_to_anchor=(x, y), frameon=False, fontsize=FS["legend"],
                      title_fontsize=FS["legend"], handlelength=1.3, columnspacing=0.9,
                      alignment="left")


# ───────────────────────────── panel a ─────────────────────────────
def panel_a(ax, var, src, name):
    d = sel(src, var, "intact")
    d = d[d.paradigm.isin(PAR6)].assign(cycle=lambda x: x.cycle.astype(str))
    box(ax, data=d, x="paradigm", y="LI", hue="cycle", order=PAR6, hue_order=CYC,
        palette=PAL, width=0.74)
    zero(ax)
    ax.set_xticks(range(6), [PARLAB[p] for p in PAR6])
    ax.set_xlabel("")
    ax.set_ylabel("Learning Index (LI)")
    ax.set_ylim(-180, 345)
    ax.set_yticks([-100, 0, 100, 200, 300])
    check_whiskers(ax, [g.LI for _, g in d.groupby(["paradigm", "cycle"])], f"a {name}")
    for (p, c), g in d.groupby(["paradigm", "cycle"]):
        q1 = np.percentile(g.LI, 25)
        STATS.append(dict(panel="a", model=name, comparison=f"LI {PARLAB[p]}".replace("\n", " "),
                          cycle=int(c), n=len(g), median=float(g.LI.median()), q1=q1,
                          solved_q1=bool(q1 > 0)))


# ───────────────────────────── panel b ─────────────────────────────
def panel_b(ax):
    rows, order = [], []
    for var, src, mod, name in MODELS:
        for c in (1, 5):
            g = f"{mod}{c}"
            order.append(g)
            xi = sel(src, var, "intact", c, "NF").LI.to_numpy()
            xm = kd(mod, "d2kd_both", c)
            assert len(xi) == len(xm) == 100
            for lab, x in (("intact", xi), ("Dop2R KD", xm)):
                rows += [dict(grp=g, cond=lab, LI=val) for val in x]
    d = pd.DataFrame(rows)
    box(ax, data=d, x="grp", y="LI", hue="cond", order=order,
        hue_order=["intact", "Dop2R KD"], palette=[C_INT, C_MAN], width=0.72)
    zero(ax)
    ax.set_ylim(-115, 215)
    ax.set_yticks([-100, -50, 0, 50, 100, 150, 200],
                  ["-100", "-50", "0 (chance)", "50", "100", "150", "200"])
    ax.get_yticklabels()[2].set_color("red")
    ax.set_xticks(range(4), ["cycle 1", "cycle 5", "cycle 1", "cycle 5"])
    ax.set_xlabel("")
    ax.set_ylabel("Learning Index (LI)")
    ax.set_title("Feature-negative discrimination (FND)", fontsize=FS["title"],
                 fontweight="bold", loc="left", pad=3)
    ax.axvline(1.5, color="0.8", lw=0.6, zorder=0)
    for x, name in ((0.5, WRAP3[GAIN]), (2.5, WRAP3[FP])):
        ax.text(x, -0.135, name, transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=FS["label"], fontweight="bold")
    # No significance marks: 100 simulated flies, p-values carry no information.
    # Medians / quartiles and the repetition gain go to the stats CSV instead.
    for j, (var, src, mod, name) in enumerate(MODELS):
        for i, c in enumerate((1, 5)):
            xi, xm = sel(src, var, "intact", c, "NF").LI.to_numpy(), kd(mod, "d2kd_both", c)
            STATS.append(dict(panel="b", model=name, comparison="FND intact vs Dop2R KD (canonical)",
                              cycle=c, n=len(xi), median_1=np.median(xi), median_2=np.median(xm),
                              q1_1=np.percentile(xi, 25), q1_2=np.percentile(xm, 25),
                              q3_1=np.percentile(xi, 75), q3_2=np.percentile(xm, 75),
                              drop_frac=round(float(np.median(xi - xm) / np.median(xi)), 3),
                              test="medians only (no p-values: simulated flies)"))
            check_whiskers(ax, [xi, xm], f"b {name} c{c}")
        g1, g5 = kd(mod, "d2kd_both", 1), kd(mod, "d2kd_both", 5)
        i1, i5 = sel(src, var, "intact", 1, "NF").LI.to_numpy(), sel(src, var, "intact", 5, "NF").LI.to_numpy()
        STATS.append(dict(panel="b", model=name, comparison="FND cycle 5 - cycle 1 (repetition gain)",
                          median_1=np.median(i5 - i1), median_2=np.median(g5 - g1), n=100,
                          test="paired median difference (intact | Dop2R KD)"))
    hm = [Line2D([], [], color=c, lw=1.6) for c in (C_INT, C_MAN)]
    ax.legend(hm, ["intact", "Dop2R knockdown in APL"], loc="upper left", frameon=False,
              fontsize=FS["legend"], handlelength=1.3, borderaxespad=0.15,
              labelspacing=0.3, handletextpad=0.5)


# ───────────────────────────── panel c ─────────────────────────────
def panel_c(ax, mod, name):
    a = d2act[(d2act.model == mod) & (d2act.cond == "intact") & d2act.paradigm.isin(PAR5)]
    d = (a.groupby(["fly", "cycle", "role"]).frac_active.mean() * 100).reset_index()
    d = d.assign(cycle=d.cycle.astype(str))
    box(ax, data=d, x="role", y="frac_active", hue="cycle", order=["CS+", "CS-"],
        hue_order=CYC, palette=PAL, width=0.74)
    ax.set_xticks([0, 1], ["CS+", "CS−"])
    ax.set_xlabel("")
    ax.set_ylabel("Active KCs at test (%)")
    ax.set_ylim(-0.4, 18.5)
    ax.set_yticks(range(0, 16, 5))
    # make the hue order readable without going back to panel a's legend
    for x0 in (0, 1):
        ax.annotate("", xy=(x0 + 0.33, 16.3), xytext=(x0 - 0.33, 16.3),
                    arrowprops=dict(arrowstyle="-|>", lw=0.6, color="0.35",
                                    mutation_scale=4, shrinkA=0, shrinkB=0))
        ax.text(x0, 16.7, "cycle 1 \u2192 5", ha="center", va="bottom",
                fontsize=FS["legend"], color="0.35")
    check_whiskers(ax, [g.frac_active for _, g in d.groupby(["role", "cycle"])], f"c {name}")
    for (r, c), g in d.groupby(["role", "cycle"]):
        x = g.frac_active.to_numpy()
        STATS.append(dict(panel="c", model=name, comparison=f"% active KCs {r} (5 paradigms)",
                          cycle=int(c), n=len(x), median=float(np.median(x)),
                          mean=float(np.mean(x)), q1=float(np.percentile(x, 25)),
                          q3=float(np.percentile(x, 75))))


# ───────────────────────────── layout ─────────────────────────────
def make():
    # layout in inches from the bottom-left corner
    #   a  6.02 .. 3.12   two stacked axes, full width
    #   b  2.48 .. 0.58   Dop2R knockdown (left)
    #   c  same band (right, 2 axes sharing y)
    fig = plt.figure(figsize=(W, H))
    ga = fig.add_gridspec(2, 1, left=0.55 / W, right=1 - 0.05 / W, top=6.02 / H,
                          bottom=3.12 / H, hspace=0.42)
    axa = [fig.add_subplot(ga[i]) for i in range(2)]
    for ax, (var, src, mod, name) in zip(axa, MODELS):
        panel_a(ax, var, src, name)
        ax.set_title(name, fontsize=FS["title"], fontweight="bold", loc="left", pad=3)
        style(ax)

    axb = fig.add_subplot(fig.add_gridspec(1, 1, left=0.85 / W, right=3.05 / W,
                                           top=2.48 / H, bottom=0.58 / H)[0])
    panel_b(axb)
    style(axb)

    gc = fig.add_gridspec(1, 2, left=3.70 / W, right=1 - 0.05 / W, top=2.48 / H,
                          bottom=0.58 / H, wspace=0.12)
    axc = [fig.add_subplot(gc[0]), None]
    axc[1] = fig.add_subplot(gc[1], sharey=axc[0])
    for k, (var, src, mod, name) in enumerate(MODELS):
        panel_c(axc[k], mod, name)
        style(axc[k])
        axc[k].set_title(WRAP[name], fontsize=FS["title"], fontweight="bold", pad=3)
        if k:
            axc[k].set_ylabel("")
            plt.setp(axc[k].get_yticklabels(), visible=False)

    cyc_legend(fig, 0.998, x=0.33)
    plabel(fig, axa[0], "a", dy=0.016)
    plabel(fig, axb, "b", dx=0.52, dy=0.038)
    plabel(fig, axc[0], "c", dx=0.52, dy=0.038)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"supp_mechanism_S7.{ext}", dpi=200)
    plt.close(fig)


make()
st = pd.DataFrame(STATS)
st.to_csv(OUT / "supp_mechanism_S7_stats.csv", index=False)
print(f"  figure {W} x {H} in, {len(st)} stats rows")
print(st[st.panel == "b"][["model", "comparison", "cycle", "median_1", "median_2", "drop_frac"]]
      .to_string(index=False))
