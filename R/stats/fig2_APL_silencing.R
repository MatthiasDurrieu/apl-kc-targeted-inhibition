# =============================================================================
#  Figure 2 — APL silencing (Shibire^ts) during training
#  Question: does blocking APL abolish performance in Differential Conditioning
#            (DC, elemental control) and Negative Patterning (NP)?
#  Design:   3 genotypes (UAS/+ control, Gal4/+ control, UAS x Gal4 experimental),
#            compared within each paradigm -> one-way ANOVA on genotype.
# =============================================================================
source(file.path("R", "stats", "stats_helpers.R"))

dat <- read_sheet("Fig1 (2)")
dat$Genotype <- as.factor(dat$Genotype)
dat$OdTest   <- as.factor(dat$OdTest)
dat$Device   <- as.factor(dat$Device)
EXPERIMENTAL <- "ShiXIIIxVT43924"          # UAS-shi^ts / VT43924-Gal4

analyse_paradigm <- function(para) {
  cat("\n==============================================================\n")
  cat(sprintf("Figure 2 — %s\n", para))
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
}

analyse_paradigm("Differential Conditioning")
analyse_paradigm("Negative Patterning")
