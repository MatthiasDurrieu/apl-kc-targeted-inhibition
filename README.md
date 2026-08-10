# apl-kc-targeted-inhibition

Welcome! This repository holds everything behind the paper:

> **Targeted inhibition through repetition solves ambiguous olfactory learning
> situations in *Drosophila*** — Durrieu et al. (in preparation)

It contains two things:

1. the **statistics and figures** for the behavioural experiments, and
2. the **computational model** formalizing the APL modulation of Kenyon Cells activity that reproduces the observed behavioral results.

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

> Durrieu et al. (in preparation). Targeted inhibition through repetition solves
> ambiguous olfactory learning situations in *Drosophila*.
