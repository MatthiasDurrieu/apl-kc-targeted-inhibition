rm(list=ls())

RatioFull <- read_excel("~/Google Drive/Thèse/Data/RatioFull.xlsx")

library(readxl)
library(AICcmodavg)
library(emmeans)
library(magrittr)
library(car)
library(lme4)
library(report)

DataFull$Genotype = as.factor(DataFull$Genotype)

Model1 = lmer(data=RatioFull, IP~ Ratio * Cond + Genotype + (1|Machine) + (1|Exp))
Model2 = lmer(data=RatioFull, IP~ Similarity * Cond + Genotype + (1|Machine) + (1|Exp))

summary(Model1)
summary(Model2)
summary(Model3)

Anova(Model1)
report(Model1)

Anova(Model2)
report(Model2)

Aov1 = aov(data=RatioFull, IP ~ Ratio * Cond + Genotype + Machine)
summary(Aov1)

PH1 = TukeyHSD(Aov1)
PH1

library(agricolae)
tx = with(RatioFull, interaction(Cond, Ratio))
Aov2=aov(IP ~ tx + Genotype + Machine, data= RatioFull)
HSD=HSD.test(Aov2, "tx", group=TRUE)
print(HSD)

library(emmeans)

Aov3 = aov(data=RatioFull, IP ~ Cond*Ratio )
summary(Aov3)

Emm1 = emmeans(Aov3, specs= ~Cond*Ratio)
Emm1

Ctrl_100 = c(1,0,0,0,0,0,0,0)
Mut_100 = c(0,1,0,0,0,0,0,0)
Ctrl_90 = c(0,0,1,0,0,0,0,0)
Mut_90 = c(0,0,0,1,0,0,0,0)
Ctrl_80 =  c(0,0,0,0,1,0,0,0)
Mut_80 = c(0,0,0,0,0,1,0,0)
Ctrl_70 = c(0,0,0,0,0,0,1,0)
Mut_70 = c(0,0,0,0,0,0,0,1)

contrast(Emm1, method= list(
  "Ctrl 100 vs 90" = Ctrl_100 - Ctrl_90,
  "Ctrl 90 vs 80" = Ctrl_90 - Ctrl_80,
  "Ctrl 80 vs 70" = Ctrl_80 - Ctrl_70,
))

contrast(Emm1, method="pairwise", by = "Ratio")
contrast(Emm1, method="pairwise", by = "Cond")

All_ctrl = (Ctrl_100 + Ctrl_90 + Ctrl_80 + Ctrl_70) /4
All_mut = (Ctrl_100 + Ctrl_90 + Ctrl_80 + Ctrl_70) /4
