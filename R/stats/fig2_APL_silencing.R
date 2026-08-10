# =============================================================================
#  Figure 2b-d — APL silencing (Shibire^ts) during a five-cycle training
#  Question: does blocking APL abolish performance in Differential Conditioning
#            (DC, elemental control, Fig 2b), Feature-Negative Discrimination
#            (FND, Fig 2c) and Negative Patterning (NP, Fig 2d)?
#  Design:   3 genotypes (UAS/+ control, Gal4/+ control, UAS x Gal4 experimental),
#            compared within each paradigm -> one-way ANOVA on genotype.
#  The two positive tasks of Figure 2 (FPD, PP) come from a separate experiment
#  and are analysed in fig2ef_positive_tasks.R.
# =============================================================================
source(file.path("R", "stats", "stats_helpers.R"))

dat <- read_sheet("Fig1 (2)")
dat$Genotype <- as.factor(dat$Genotype)
dat$OdTest   <- as.factor(dat$OdTest)
dat$Device   <- as.factor(dat$Device)
EXPERIMENTAL <- "ShiXIIIxVT43924"          # UAS-shi^ts / VT43924-Gal4

PANEL <- c("Differential Conditioning" = "2b",
           "Negative Featuring"        = "2c (Feature-Negative Discrimination)",
           "Negative Patterning"       = "2d")

analyse_paradigm <- function(para) {
  cat("\n==============================================================\n")
  cat(sprintf("Figure %s — %s\n", PANEL[[para]], para))
  cat("==============================================================\n")
  d <- droplevels(subset(dat, Para == para))

  # AICc model selection: genotype effect, optionally correcting for the tested
  # odour pair and the conditioning device (batch covariates).
  models <- list(
    "Genotype"                 = aov(IP ~ Genotype, data = d),
    "Genotype + OdTest"        = aov(IP ~ Genotype + OdTest, data = d),
    "Genotype + Device"        = aov(IP ~ Genotype + Device, data = d),
    "Genotype + OdTest+Device" = aov(IP ~ Genotype + OdTest + Device, data = d)
  )
  best <- select_by_aicc(models)

  cat("\nANOVA (selected model):\n"); print(anova(best))
  cat("\nTukey HSD (genotype):\n"); print(TukeyHSD(aov(IP ~ Genotype, data = d), "Genotype"))
  cat("\n"); effect_sizes_vs_experimental(d, EXPERIMENTAL)
  cat("\n"); chance_tests(d)

  # Robustness check: linear mixed-effects model with random device / day.
  cat("\nRobustness (LMM, random Device + Exp):\n")
  print(Anova(lmer(IP ~ Genotype + (1 | Device) + (1 | Exp), data = d)))
}

analyse_paradigm("Differential Conditioning")   # Fig 2b
analyse_paradigm("Negative Featuring")          # Fig 2c — FND
analyse_paradigm("Negative Patterning")         # Fig 2d
