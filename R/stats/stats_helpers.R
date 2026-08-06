# =============================================================================
#  Shared helpers for the behavioural statistical analysis
#  (APL / targeted-inhibition study).
#
#  These functions are sourced by the per-figure analysis scripts in this folder.
#  The analysis strategy is uniform and follows the biological question of each
#  experiment:
#    * "Does a manipulation abolish performance in a paradigm?"  -> one-way ANOVA
#      on genotype (+ AICc-selected batch covariates), Tukey HSD post-hoc, and a
#      one-sample t-test of every group against chance level (0).
#    * "Does a manipulation affect the improvement across training repetition?"
#      -> a condition x cycle-number interaction in a factorial linear model.
#
#  Effect sizes (Cohen's d, Hedges' g) and bootstrap CIs of the control-minus-
#  experimental difference are reported for the key comparisons.
#
#  Run the per-figure scripts from the repository root, e.g.
#      Rscript R/stats/fig2_APL_silencing.R
# =============================================================================

library(readxl)
library(AICcmodavg)   # AICc model selection (aictab)
library(emmeans)      # estimated marginal means / planned contrasts
library(car)          # Anova() (type-II/III) for mixed models
library(lme4)         # linear mixed-effects robustness checks

# Path to the raw data, relative to the repository root.
DATA_XLSX <- file.path("data", "FigArt2.xlsx")

read_sheet <- function(sheet) as.data.frame(read_excel(DATA_XLSX, sheet = sheet))

# ---- AICc model selection ---------------------------------------------------
# `models` is a named list of fitted aov() objects; prints the AICc table and
# returns the best-supported model.
select_by_aicc <- function(models) {
  tab <- aictab(models, modnames = names(models))
  print(tab)
  best_name <- as.character(tab$Modnames[tab$Delta_AICc == 0])
  cat(sprintf("--> AICc-selected model: %s\n", best_name))
  models[[best_name]]
}

# ---- One-sample tests against chance level (0) ------------------------------
# Reported for every group, consistently across the whole study.
chance_tests <- function(df, group = "Genotype", y = "IP") {
  cat("Chance-level tests (one-sample t vs 0):\n")
  for (g in unique(df[[group]])) {
    x <- df[[y]][df[[group]] == g]
    x <- x[!is.na(x)]
    tt <- t.test(x, mu = 0)
    dz <- mean(x) / sd(x)                       # one-sample Cohen's d
    cat(sprintf("  %-20s mean=%+.3f  t(%d)=%+.2f  p=%.4g  d=%+.2f%s\n",
                g, mean(x), tt$parameter, tt$statistic, tt$p.value, dz,
                if (tt$p.value >= 0.05) "  (at chance)" else ""))
  }
}

# ---- Effect size: control vs experimental -----------------------------------
# Cohen's d (pooled SD), small-sample-corrected Hedges' g, and a percentile
# bootstrap 95% CI of mean(a) - mean(b).
effect_size <- function(a, b, label = "", n_boot = 10000, seed = 1) {
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  na <- length(a); nb <- length(b)
  sp <- sqrt(((na - 1) * var(a) + (nb - 1) * var(b)) / (na + nb - 2))
  d  <- (mean(a) - mean(b)) / sp
  g  <- d * (1 - 3 / (4 * (na + nb) - 9))
  set.seed(seed)
  boot <- replicate(n_boot, mean(sample(a, na, TRUE)) - mean(sample(b, nb, TRUE)))
  ci <- quantile(boot, c(0.025, 0.975))
  cat(sprintf("  %-28s diff=%+.3f  d=%+.2f  g=%+.2f  95%%CI[%+.3f, %+.3f]\n",
              label, mean(a) - mean(b), d, g, ci[1], ci[2]))
}

# Convenience: run each control against the experimental (UAS x Gal4) line.
effect_sizes_vs_experimental <- function(df, experimental, group = "Genotype", y = "IP") {
  cat(sprintf("Effect sizes (control vs %s):\n", experimental))
  exp_vals <- df[[y]][df[[group]] == experimental]
  for (g in setdiff(unique(df[[group]]), experimental)) {
    effect_size(df[[y]][df[[group]] == g], exp_vals, label = paste(g, "vs exp."))
  }
}
