# =============================================================================
#  Figure 5b — D2 dopamine receptor in APL and improvement through repetition
#  Question: does knocking down the D2 receptor in APL abolish the improvement
#            of Feature-Negative discrimination across training cycles?
#  Design:   condition (control vs D2-KD) x cycle-number (1 vs 5) factorial model.
#  Note:     the omnibus condition x cycle interaction is only marginal, which is
#            precisely why we take the additional, hypothesis-driven step of
#            testing planned contrasts on the estimated marginal means.
# =============================================================================
source(file.path("R", "stats", "stats_helpers.R"))

d2 <- read_sheet("D2")
d2 <- droplevels(subset(d2, Para == "NegativeFeaturing"))
for (col in c("Genotype", "NbCycle", "Cond", "Machine", "Exp"))
  if (col %in% names(d2)) d2[[col]] <- as.factor(d2[[col]])

# ---- AICc model selection ---------------------------------------------------
cat("Figure 5b — D2-RNAi, Feature-Negative Discrimination (FND)\n")
models <- list(
  "Cond*NbCycle"                    = aov(IP ~ Cond * NbCycle, data = d2),
  "Cond*NbCycle + Exp"              = aov(IP ~ Cond * NbCycle + Exp, data = d2),
  "Cond*NbCycle + Machine"          = aov(IP ~ Cond * NbCycle + Machine, data = d2),
  "Cond*NbCycle + Machine + Exp"    = aov(IP ~ Cond * NbCycle + Machine + Exp, data = d2),
  "Cond*NbCycle + Genotype"         = aov(IP ~ Cond * NbCycle + Genotype, data = d2),
  "Cond*NbCycle + Genotype + Exp"   = aov(IP ~ Cond * NbCycle + Genotype + Exp, data = d2),
  "Cond*NbCycle + Genotype+Mach+Exp"= aov(IP ~ Cond * NbCycle + Genotype + Machine + Exp, data = d2)
)
best <- select_by_aicc(models)

cat("\nANOVA (selected model): overall repetition effect (NbCycle) and the\n",
    "control x cycle interaction (marginal — see planned contrasts below):\n")
print(anova(best))

# ---- Does genotype matter?  Justifies pooling the five genotypes into --------
#      controls vs D2 knockdown.  Genotype is added to the AICc-selected model
#      and tested; the reported interaction above comes from the selected model.
cat("\nGenotype added to the selected model (tested to justify pooling; the five\n",
    "genotypes are the two D2-RNAi/VT43924 lines and their three controls):\n")
print(Anova(update(best, . ~ . + Genotype), type = 2))

# ---- Planned contrasts on estimated marginal means --------------------------
cat("\nPlanned contrasts (estimated marginal means of Cond x NbCycle):\n")
emm <- emmeans(best, specs = ~ Cond * NbCycle)
print(emm)
# order of levels follows emmeans(emm): construct contrasts explicitly.
lv <- as.data.frame(emm)[, c("Cond", "NbCycle")]
vec <- function(cond, cyc) as.numeric(lv$Cond == cond & lv$NbCycle == cyc)
print(contrast(emm, method = list(
  "repetition in controls (5c-1c)" = vec("Ctrl", "5 cycles") - vec("Ctrl", "1 cycle"),
  "repetition in D2-KD (5c-1c)"    = vec("Mutant", "5 cycles") - vec("Mutant", "1 cycle"),
  "1 cycle: control vs D2-KD"      = vec("Ctrl", "1 cycle") - vec("Mutant", "1 cycle"),
  "5 cycles: control vs D2-KD"     = vec("Ctrl", "5 cycles") - vec("Mutant", "5 cycles")
)))

# ---- Robustness check: linear mixed-effects model ---------------------------
cat("\nRobustness (LMM, random Machine + Exp):\n")
print(Anova(lmer(IP ~ Cond * NbCycle + Genotype + (1 | Machine) + (1 | Exp), data = d2)))
