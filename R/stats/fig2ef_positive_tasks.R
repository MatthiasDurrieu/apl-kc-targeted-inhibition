# =============================================================================
#  Figure 2e-f — APL silencing on the positive (elementally solvable) tasks
#  Question: does blocking APL affect Feature-Positive Discrimination (FPD,
#            Fig 2e) or Positive Patterning (PP, Fig 2f)?
#  Design:   3-genotype comparison within each paradigm -> one-way ANOVA.
#  Note:     "Positive Featuring" is the data-file name for the paradigm the
#            manuscript calls Feature-Positive Discrimination (FPD).
# =============================================================================
source(file.path("R", "stats", "stats_helpers.R"))

dat <- read_sheet("Fig2")
dat$Genotype <- as.factor(dat$Genotype)
dat$OdTest   <- as.factor(dat$OdTest)
dat$Device   <- as.factor(dat$Device)
EXPERIMENTAL <- "ShiXIIIxVT43924"

PANEL <- c("Positive Featuring"  = "2e — Feature-Positive Discrimination (FPD)",
           "Positive Patterning" = "2f — Positive Patterning (PP)")

analyse_paradigm <- function(para) {
  cat("\n==============================================================\n")
  cat(sprintf("Figure %s\n", PANEL[[para]]))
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

  # Robustness check: linear mixed-effects model with random device / day.
  cat("\nRobustness (LMM, random Device + Exp):\n")
  print(Anova(lmer(IP ~ Genotype + (1 | Device) + (1 | Exp), data = d)))
}

analyse_paradigm("Positive Featuring")    # Fig 2e — FPD
analyse_paradigm("Positive Patterning")   # Fig 2f — PP
