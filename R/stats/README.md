# Behavioural statistical analysis (R)

One script per figure, each self-contained and runnable from the repository root:

| Script | Figure | Question |
|--------|--------|----------|
| `fig2_APL_silencing.R`            | Fig 2  | Does APL silencing abolish DC / NP? |
| `fig3_GABA_octopamine.R`          | Fig 3  | Is NP impaired by Gad-RNAi or Tbh-RNAi in APL? |
| `fig4_repetition_and_CS_timing.R` | Fig 4  | (a) does APL silencing affect improvement across cycles? (c) which CS phase needs APL? |
| `fig5_D2_receptor.R`              | Fig 5  | Does D2 knockdown abolish improvement across cycles? |
| `figS4_positive_patterning.R`     | Fig S4 | Does APL silencing affect Positive Patterning / Featuring? |

`stats_helpers.R` holds the shared machinery (AICc model selection, chance-level
tests, effect sizes with bootstrap CIs).

**Analysis strategy** (uniform, question-driven):
- *Effect in a paradigm* → one-way ANOVA on genotype (+ AICc-selected batch
  covariates) + Tukey HSD + one-sample *t* vs chance (0) for every group.
- *Effect on improvement across repetition* → condition × cycle interaction in a
  factorial model; for D2 the marginal interaction motivates planned contrasts.
- Effect sizes (Cohen's *d*, Hedges' *g*) and bootstrap 95% CIs accompany the key
  comparisons; linear mixed models (random device/day) are reported as a
  robustness check.

Run e.g.:
```bash
Rscript R/stats/fig2_APL_silencing.R
```

A parallel implementation in Python (`scripts/stats_report.py`, `src/…/stats.py`)
computes the same statistics as an independent cross-check; both read the tidy
per-experiment CSVs in `data/behaviour/`.

The original single-file version is archived under `R/legacy/`.
