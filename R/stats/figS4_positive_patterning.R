# =============================================================================
#  Supplementary Figure S4 — APL silencing on Positive Patterning / Featuring
#  Question: does blocking APL affect the (elementally solvable) positive tasks?
#  Design:   3-genotype comparison within each paradigm -> one-way ANOVA.
# =============================================================================
source(file.path("R", "stats", "stats_helpers.R"))

dat <- read_sheet("Fig2")
dat$Genotype <- as.factor(dat$Genotype)
dat$OdTest   <- as.factor(dat$OdTest)
dat$Device   <- as.factor(dat$Device)
EXPERIMENTAL <- "ShiXIIIxVT43924"

analyse_paradigm <- function(para) {
  cat("\n==============================================================\n")
  cat(sprintf("Supp Fig S4 — %s\n", para))
  cat("==============================================================\n")
  d <- droplevels(subset(dat, Para == para))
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

analyse_paradigm("Positive Patterning")
analyse_paradigm("Positive Featuring")
