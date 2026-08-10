# =============================================================================
#  Figure 3 — Neurotransmitter dependence of NP (RNAi knockdown in APL)
#  Question: is NP impaired by knocking down GABA synthesis (Gad) or octopamine
#            synthesis (Tbh) in APL neurons?
#  Design:   two independent 3-genotype comparisons (Gad set, Tbh set), each
#            sharing the VT43924/+ (Gal4) control -> one-way ANOVA on genotype.
# =============================================================================
source(file.path("R", "stats", "stats_helpers.R"))

dat <- read_sheet("GadTbh")
dat$Genotype  <- as.factor(dat$Genotype)
dat$OdorsTest <- as.factor(dat$OdorsTest)
dat$Device    <- as.factor(dat$Device)

analyse_set <- function(genos, experimental, title) {
  cat("\n==============================================================\n")
  cat(sprintf("Figure 3 — %s\n", title))
  cat("==============================================================\n")
  d <- droplevels(subset(dat, Genotype %in% genos))

  models <- list(
    "Genotype"                  = aov(IP ~ Genotype, data = d),
    "Genotype + OdorsTest"      = aov(IP ~ Genotype + OdorsTest, data = d),
    "Genotype + Device"         = aov(IP ~ Genotype + Device, data = d),
    "Genotype + OdorsTest+Dev." = aov(IP ~ Genotype + OdorsTest + Device, data = d)
  )
  best <- select_by_aicc(models)

  cat("\nANOVA (selected model):\n"); print(anova(best))
  cat("\nTukey HSD (genotype):\n"); print(TukeyHSD(aov(IP ~ Genotype, data = d), "Genotype"))
  cat("\n"); effect_sizes_vs_experimental(d, experimental)
  cat("\n"); chance_tests(d)

  # Robustness check: linear mixed-effects model with random device / day.
  cat("\nRobustness (LMM, random Device + Exp):\n")
  print(Anova(lmer(IP ~ Genotype + (1 | Device) + (1 | Exp), data = d)))
}

analyse_set(c("CSxGAD_RNAi", "VT43924xGAD_RNAi", "VT43924xCS"),
            "VT43924xGAD_RNAi", "Gad-RNAi (GABA synthesis)")
analyse_set(c("CSxTBH_RNAi", "VT43924xTBH_RNAi", "VT43924xCS"),
            "VT43924xTBH_RNAi", "Tbh-RNAi (octopamine synthesis)")
