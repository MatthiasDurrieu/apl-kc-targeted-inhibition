# apl-kc-targeted-inhibition

Welcome! This repository holds everything behind the paper:

> **Targeted inhibition through repetition enables the resolution of ambiguous
> olfactory learning situations in *Drosophila*** — Durrieu et al. (in preparation)

It contains two things:

1. the **statistics and figures** for the behavioral experiments, and
2. the **computational model** formalizing the APL modulation of Kenyon cell activity that reproduces the observed behavioral results.

Everything comes in a **Python version (canonical)** and an **R implementation
(original)** — R is the code first used for the study, kept for reference; the
Python version is the maintained one and is what produces the reported values.
Both read the same data and fit the same AICc-selected models;
`scripts/verify_stats.py` re-checks every value quoted in the paper against the
raw data and exits non-zero if anything has drifted.

## Setup

Python needs [uv](https://docs.astral.sh/uv/):

```bash
git clone https://github.com/MatthiasDurrieu/apl-kc-targeted-inhibition.git
cd apl-kc-targeted-inhibition
uv sync --extra dev
```

## Reproduce the paper's figures and statistics

```bash
uv run python scripts/run_all_figures.py     # all figures → figures/{svg,pdf,png}/
uv run python scripts/stats_report.py         # all statistics → STATS_REPORT.txt + Table S1
uv run python scripts/verify_stats.py         # re-check every value quoted in the paper
```

The raw data behind these lives in [`data/`](data/) — one tidy CSV per
experiment, documented column-by-column in [`data/README.md`](data/README.md).

## Run the model yourself

The model code is in
[`src/apl_kc_targeted_inhibition/model/`](src/apl_kc_targeted_inhibition/model/),
with a user guide in [`model/README.md`](model/README.md):

```bash
uv run python scripts/run_model.py --save-csv
```

Or explore it interactively, with live rendering, in the Streamlit app — load one
of the ready-made configs in [`configs/`](configs/) or dial in your own:

```bash
uv run streamlit run app/explorer.py
```

### Two implementations of targeted CS− inhibition

The paper's model implements targeted CS− inhibition as **KC gain modulation**:
during each non-reinforced (CS−) presentation, APL progressively scales down the
output of the Kenyon cells that fire, without changing whether they fire
(`kc_coef`, set by `cr_cs_minus` in [`configs/default.toml`](configs/default.toml)).
The Discussion compares it with an alternative, **KC firing probability
modulation**: APL inhibition of the CS− KCs grows *before* the spike threshold,
so those KCs become progressively less likely to fire (`apl_coef`), while
reinforcement restores the firing probability of CS+ KCs.

Both reproduce the behavioral repertoire. They differ under Dop2R knockdown in
APL, where only gain modulation matches the flies (one-cycle learning spared,
improvement with repetition abolished), and they make a testable prediction:
the fraction of KCs responding to the non-reinforced odor stays constant under
gain modulation but collapses under firing probability modulation.

The alternative implementation, its simulations and the supplementary figure
comparing the two are in
[`scripts/sweep_apl_mechanism/`](scripts/sweep_apl_mechanism/) (not run by
`run_all_figures.py`):

```bash
uv run --with scipy --with pandas python scripts/sweep_apl_mechanism/fp_sweep.py        # gain modulation (paper model), intact + APL silencing
uv run --with scipy --with pandas python scripts/sweep_apl_mechanism/fp_sweep.py 6      # gain modulation, APL-silenced variant
uv run --with scipy --with pandas python scripts/sweep_apl_mechanism/fpr_sweep.py       # firing probability modulation, intact + APL silencing
uv run --with scipy --with pandas python scripts/sweep_apl_mechanism/fpo_sweep.py       # reference variants used by fpr_score.py
uv run --with scipy --with pandas python scripts/sweep_apl_mechanism/d2r_sweep.py kd    # Dop2R knockdown in APL, both mechanisms
uv run --with scipy --with pandas python scripts/sweep_apl_mechanism/fpr_score.py       # grades both mechanisms against literature and data
uv run --with scipy --with pandas python scripts/sweep_apl_mechanism/make_supp_mechanism_S7.py   # the figure
```

The figure alone rebuilds from the stored CSVs in the folder; the sweeps regenerate
the full parameter grids (not stored in git). See the folder's
[`README.md`](scripts/sweep_apl_mechanism/README.md) for each file's role.

The variant shown in the paper is `FPr_0.1_0.05_G1_1.0`; `fpr_score.py` grades
both mechanisms against the literature and our data, and `fp_STATE.md` logs how
the comparison was set up.

## Legacy R implementation

The original R code lives under [`R/`](R/): `R/stats/` (statistics, one script per
figure), `R/model/` (the original R model), and `R/legacy/` (the original figure
scripts, kept verbatim). It reproduces the same results and reads the same
`data/behaviour/` CSVs. Requires R ≥ 4.0 with:

```r
install.packages(c(
  "AICcmodavg", "emmeans", "car", "lme4",                       # statistics
  "ggplot2", "ggsignif", "ggpubr", "ggthemes", "cowplot",       # figures
  "gridExtra", "viridis", "magrittr", "readxl"
))
```

Run e.g. `Rscript R/stats/fig2_APL_silencing.R`. See [`R/stats/README.md`](R/stats/README.md).

## How the statistics work

Uniform and question-driven, identical across Python and R:

- *Does a manipulation abolish performance in a paradigm?* → one-way ANOVA on
  genotype (plus AICc-selected batch covariates), Tukey HSD, and a one-sample
  *t*-test of every group against chance (0).
- *Does a manipulation affect improvement across training repetition?* → a
  condition × cycle-number interaction in a factorial model.

Effect sizes (Cohen's *d*, Hedges' *g*) with bootstrap 95% CIs accompany the key
comparisons, and every model is refitted as a linear mixed model with random
intercepts for device and experimental day as a robustness check. Full
per-figure output — AICc candidate tables, post-hoc comparisons, one-sample
tests against chance, planned contrasts and effect sizes — is in
`STATS_REPORT.txt`.

## Repository map

```
data/            all data as CSV (data/README.md); original xlsx in data/legacy/
configs/         TOML parameter sets for the model
scripts/         command-line entry points (figures, stats, model)
src/apl_kc_targeted_inhibition/
  model/           the Python model + user guide
  figures.py       all publication figures
  stats.py         pure-NumPy statistics (ANOVA, Tukey, AICc, effect sizes)
app/             Streamlit model explorer
R/               legacy R implementation (stats/, model/, legacy/)
figures/         generated figures        tables/   generated LaTeX stats table
notebooks/       Jupyter notebooks
```

## Citation

> Durrieu et al. (in preparation). Targeted inhibition through repetition enables
> the resolution of ambiguous olfactory learning situations in *Drosophila*.
