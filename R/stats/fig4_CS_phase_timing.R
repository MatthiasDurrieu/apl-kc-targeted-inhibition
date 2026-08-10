# =============================================================================
#  Figure 4b — Which phase of the training cycle needs APL?
#  APL is silenced selectively during the CS+ or during the CS- presentations.
#  Question: (i) is Negative Patterning abolished within each phase condition?
#                -> per-phase genotype comparison (one-way ANOVA + Tukey);
#            (ii) does the phase of the block matter?
#                -> condition x phase interaction in a factorial model.
#  All models use the same AICc covariate backbone as the rest of the study
#  (candidate nuisance covariates: tested-odour pair, conditioning device,
#  experimental day), so the reported F values match Table S1.
# =============================================================================
source(file.path("R", "stats", "stats_helpers.R"))

EXPERIMENTAL <- "ShiXIIIxVT43924"

cat("\n##############  Figure 4b — CS+ vs CS- selective block  ##############\n")
cs <- read_sheet("Fig3_2")
for (col in c("Genotype", "PhaseBloc", "Cond", "OdTest", "Device", "Exp"))
  if (col %in% names(cs)) cs[[col]] <- as.factor(cs[[col]])

# ---- (i) Per-phase genotype comparison --------------------------------------
# Post-hoc contrasts are taken on the estimated marginal means (covariate-
# adjusted Tukey) via emmeans.
for (phase in c("CSminus_Bloc", "CSplus_Bloc")) {
  cat(sprintf("\n--- %s: genotype comparison (AICc covariate selection) ---\n", phase))
  d <- droplevels(subset(cs, PhaseBloc == phase))
  models <- list(
    "Genotype"                   = aov(IP ~ Genotype, data = d),
    "Genotype + OdTest"          = aov(IP ~ Genotype + OdTest, data = d),
    "Genotype + Device"          = aov(IP ~ Genotype + Device, data = d),
    "Genotype + OdTest + Device" = aov(IP ~ Genotype + OdTest + Device, data = d)
  )
  best <- select_by_aicc(models)
  print(Anova(best, type = 2))                       # covariate-adjusted genotype F
  if (phase == "CSminus_Bloc")
    print(pairs(emmeans(best, "Genotype")))          # Tukey on estimated marginal means
  effect_sizes_vs_experimental(d, EXPERIMENTAL)
  chance_tests(d)
}

# ---- (ii) Does the phase of the block matter? -------------------------------
# Condition (Ctrl vs Mutant) x phase (CS+ vs CS-) interaction.
cat("\n--- CS+/CS-: condition x phase interaction (AICc model selection) ---\n")
models <- list(
  "Cond*PhaseBloc"                 = aov(IP ~ Cond * PhaseBloc, data = cs),
  "Cond*PhaseBloc + OdTest"        = aov(IP ~ Cond * PhaseBloc + OdTest, data = cs),
  "Cond*PhaseBloc + Device"        = aov(IP ~ Cond * PhaseBloc + Device, data = cs),
  "Cond*PhaseBloc + OdTest+Dev"    = aov(IP ~ Cond * PhaseBloc + OdTest + Device, data = cs),
  "Cond*PhaseBloc + OdTest+Exp"    = aov(IP ~ Cond * PhaseBloc + OdTest + Exp, data = cs),
  "Cond*PhaseBloc + OdTest+Dev+Exp"= aov(IP ~ Cond * PhaseBloc + OdTest + Device + Exp, data = cs)
)
best_cs <- select_by_aicc(models)
cat("\nANOVA (selected model) — see the Cond:PhaseBloc interaction term:\n")
print(anova(best_cs))

# Robustness check: linear mixed-effects model with random device / day.
cat("\nRobustness (LMM, random Device + Exp):\n")
print(Anova(lmer(IP ~ Cond * PhaseBloc + OdTest + (1 | Device) + (1 | Exp), data = cs)))
