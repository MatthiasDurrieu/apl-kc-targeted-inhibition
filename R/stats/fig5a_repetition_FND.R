# =============================================================================
#  Figure 5a — APL silencing and the improvement of FND across repetition
#  Feature-Negative Discrimination (FND; "Negative Featuring" in the data files)
#  trained for either one or five cycles, with APL silenced during training.
#  Question: (i) is FND abolished after a single cycle?
#                -> genotype comparison within the one-cycle subset;
#            (ii) does APL silencing affect the IMPROVEMENT across repetition?
#                -> condition x cycle-number interaction in a factorial model.
#  The five-cycle genotype comparison is the same experiment as Figure 2c and is
#  reported there (see fig2_APL_silencing.R).
# =============================================================================
source(file.path("R", "stats", "stats_helpers.R"))

EXPERIMENTAL <- "ShiXIIIxVT43924"

cat("\n##############  Figure 5a — FND, 1 vs 5 cycles  ##############\n")
nf <- read_sheet("Fig3")
for (col in c("Genotype", "NbCycle", "Cond", "OdTest", "Device", "Exp"))
  if (col %in% names(nf)) nf[[col]] <- as.factor(nf[[col]])

# ---- (i) Per-cycle genotype comparison (same AICc backbone as elsewhere) -----
for (cyc in c("1 cycle", "5 cycles")) {
  cat(sprintf("\n--- FND, %s: genotype comparison (AICc covariate selection) ---\n", cyc))
  d <- droplevels(subset(nf, NbCycle == cyc))
  models <- list(
    "Genotype"                   = aov(IP ~ Genotype, data = d),
    "Genotype + OdTest"          = aov(IP ~ Genotype + OdTest, data = d),
    "Genotype + Device"          = aov(IP ~ Genotype + Device, data = d),
    "Genotype + OdTest + Device" = aov(IP ~ Genotype + OdTest + Device, data = d)
  )
  best <- select_by_aicc(models)
  cat("\nANOVA (selected model):\n"); print(Anova(best, type = 2))
  if (cyc == "5 cycles")
    print(TukeyHSD(aov(IP ~ Genotype, data = d), "Genotype"))
  effect_sizes_vs_experimental(d, EXPERIMENTAL)
  chance_tests(d)
}

# ---- (ii) Improvement across cycles = condition x cycle interaction ----------
cat("\n--- FND: condition x cycle interaction (AICc model selection) ---\n")
models <- list(
  "Cond*NbCycle"                    = aov(IP ~ Cond * NbCycle, data = nf),
  "Cond*NbCycle + Exp"              = aov(IP ~ Cond * NbCycle + Exp, data = nf),
  "Cond*NbCycle + Device"           = aov(IP ~ Cond * NbCycle + Device, data = nf),
  "Cond*NbCycle + Device + Exp"     = aov(IP ~ Cond * NbCycle + Device + Exp, data = nf),
  "Cond*NbCycle + Genotype"         = aov(IP ~ Cond * NbCycle + Genotype, data = nf),
  "Cond*NbCycle + Genotype + Exp"   = aov(IP ~ Cond * NbCycle + Genotype + Exp, data = nf),
  "Cond*NbCycle + Genotype+Dev+Exp" = aov(IP ~ Cond * NbCycle + Genotype + Device + Exp, data = nf)
)
best_nf <- select_by_aicc(models)
cat("\nANOVA (selected model) — see the Cond:NbCycle interaction term:\n")
print(anova(best_nf))

# Robustness check: linear mixed-effects model with random device / day.
cat("\nRobustness (LMM, random Device + Exp):\n")
print(Anova(lmer(IP ~ Cond * NbCycle + Genotype + (1 | Device) + (1 | Exp), data = nf)))
