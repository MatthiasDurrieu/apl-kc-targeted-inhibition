# =============================================================================
#  Figure 4 — When is APL required?
#  (a) NF over 1 vs 5 training cycles: does APL silencing affect the
#      IMPROVEMENT across repetition?  -> condition x cycle interaction.
#  (c) APL silenced selectively during CS+ or during CS-: which phase matters?
#      -> per-phase genotype comparison + condition x phase interaction.
# =============================================================================
source(file.path("R", "stats", "stats_helpers.R"))

EXPERIMENTAL <- "ShiXIIIxVT43924"

# ---- (a) Feature-Negative discrimination, 1 vs 5 cycles ---------------------
cat("\n##############  Figure 4a — NF, 1 vs 5 cycles  ##############\n")
nf <- read_sheet("Fig3")
for (col in c("Genotype", "NbCycle", "Cond", "Device", "Exp"))
  if (col %in% names(nf)) nf[[col]] <- as.factor(nf[[col]])

# Per-cycle genotype comparison (is discrimination abolished at each cycle count?)
for (cyc in c("1 cycle", "5 cycles")) {
  cat(sprintf("\n--- NF, %s: genotype comparison ---\n", cyc))
  d <- droplevels(subset(nf, NbCycle == cyc))
  print(anova(aov(IP ~ Genotype, data = d)))
  if (cyc == "5 cycles")
    print(TukeyHSD(aov(IP ~ Genotype, data = d), "Genotype"))
  effect_sizes_vs_experimental(d, EXPERIMENTAL)
  chance_tests(d)
}

# Improvement-across-cycles question = condition (Ctrl vs Mutant) x cycle interaction.
cat("\n--- NF: control x cycle interaction (AICc model selection) ---\n")
models <- list(
  "Cond*NbCycle"                 = aov(IP ~ Cond * NbCycle, data = nf),
  "Cond*NbCycle + Exp"           = aov(IP ~ Cond * NbCycle + Exp, data = nf),
  "Cond*NbCycle + Device"        = aov(IP ~ Cond * NbCycle + Device, data = nf),
  "Cond*NbCycle + Genotype"      = aov(IP ~ Cond * NbCycle + Genotype, data = nf),
  "Cond*NbCycle + Genotype+Dev+Exp" = aov(IP ~ Cond * NbCycle + Genotype + Device + Exp, data = nf)
)
best_nf <- select_by_aicc(models)
cat("\nANOVA (selected model) — see the Cond:NbCycle interaction term:\n")
print(anova(best_nf))
# Robustness check: linear mixed-effects model with random device / day.
cat("\nRobustness (LMM, random Device + Exp):\n")
print(Anova(lmer(IP ~ Cond * NbCycle + Genotype + (1 | Device) + (1 | Exp), data = nf)))

# ---- (c) APL silenced during CS+ vs CS- -------------------------------------
cat("\n\n##############  Figure 4c — CS+ vs CS- selective block  ##############\n")
cs <- read_sheet("Fig3_2")
for (col in c("Genotype", "PhaseBloc", "Cond", "OdTest", "Device", "Exp"))
  if (col %in% names(cs)) cs[[col]] <- as.factor(cs[[col]])

# Per-phase genotype comparison uses the same AICc covariate backbone as the
# rest of the study (candidate nuisance covariates: tested-odour, device), so
# the reported F and post-hoc match the manuscript. Post-hoc contrasts are taken
# on the estimated marginal means (covariate-adjusted Tukey) via emmeans.
for (phase in c("CSplus_Bloc", "CSminus_Bloc")) {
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

cat("\n--- CS+/CS-: control x phase interaction (AICc model selection) ---\n")
models <- list(
  "Cond*PhaseBloc"                 = aov(IP ~ Cond * PhaseBloc, data = cs),
  "Cond*PhaseBloc + OdTest"        = aov(IP ~ Cond * PhaseBloc + OdTest, data = cs),
  "Cond*PhaseBloc + OdTest+Exp"    = aov(IP ~ Cond * PhaseBloc + OdTest + Exp, data = cs),
  "Cond*PhaseBloc + OdTest+Dev+Exp"= aov(IP ~ Cond * PhaseBloc + OdTest + Device + Exp, data = cs)
)
best_cs <- select_by_aicc(models)
cat("\nANOVA (selected model) — see the Cond:PhaseBloc interaction term:\n")
print(anova(best_cs))
