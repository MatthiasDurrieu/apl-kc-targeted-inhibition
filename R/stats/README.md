# Behavioural statistical analysis (R)

One script per figure, each self-contained and runnable from the repository root:

| Script | Figure | Question |
|--------|--------|----------|
| `fig2_APL_silencing.R`      | Fig 2b–d | Does APL silencing abolish DC / FND / NP? |
| `fig2ef_positive_tasks.R`   | Fig 2e–f | Does APL silencing affect FPD / PP? |
| `fig3_GABA_octopamine.R`    | Fig 3    | Is NP impaired by Gad-RNAi or Tβh-RNAi in APL? |
| `fig4_CS_phase_timing.R`    | Fig 4b   | Which CS phase needs APL? (per-phase ANOVA + condition × phase interaction) |
| `fig5a_repetition_FND.R`    | Fig 5a   | Does APL silencing affect the improvement of FND across cycles? |
| `fig5b_D2_receptor.R`       | Fig 5b   | Does D2 knockdown abolish improvement across cycles? |

Paradigm names in the data files predate the manuscript's terminology:
"Negative Featuring" = Feature-Negative Discrimination (FND) and
"Positive Featuring" = Feature-Positive Discrimination (FPD).

`stats_helpers.R` holds the shared machinery (AICc model selection, chance-level
tests, effect sizes with bootstrap CIs).

**Analysis strategy** (uniform, question-driven):
- *Effect in a paradigm* → one-way ANOVA on genotype (+ AICc-selected batch
  covariates) + Tukey HSD + one-sample *t* vs chance (0) for every group.
- *Effect on improvement across repetition* → condition × cycle interaction in a
  factorial model; for D2 the marginal interaction motivates planned contrasts.
- Effect sizes (Cohen's *d*, Hedges' *g*) and bootstrap 95% CIs accompany the key
  comparisons; every script additionally refits its model as a linear mixed model
  with random intercepts for device and experimental day, as a robustness check.

Run e.g.:
```bash
Rscript R/stats/fig2_APL_silencing.R
```

The canonical analysis is the Python implementation (`scripts/stats_report.py`,
`src/…/stats.py`), which writes `STATS_REPORT.txt` and the supplementary
statistics table; `scripts/verify_stats.py` re-checks every reported value by an
independent route. These R scripts fit the same AICc-selected models on the same
tidy per-experiment CSVs in `data/behaviour/` and are the original analysis code.

The original single-file version is archived under `R/legacy/`.
