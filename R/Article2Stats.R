rm(list=ls())

library(car)
library(AICcmodavg)
library(emmeans)
library(magrittr)
library(MuMIn)
library(lme4)
library(sjstats)

#### Fig1-related stats ####
#Distribution fit

qqp(Data1$IP, "norm")

qqp(Data1$IP, "lnorm")

#poisson distribution requires integers

#gamma distribution requires values >=0

Data1 = DataFig1

Data1$ParaCond = interaction (Data1$Para, Data1$Cond)

aov1 = aov(data=Data1, IP~Genotype*Para + Device + OdTest)
aov2 = aov(data=Data1, IP~Genotype*Para + Device)
aov3 = aov(data=Data1, IP~Genotype*Para + OdTest)
aov4 = aov(data=Data1, IP~Genotype*Para)

model.set = list(aov1, aov2, aov3, aov4)
model.names = c('Full', 'Device only', 'odour only', 'simple')
aictab(model.set, modnames = model.names)

anova(aov4)

Data1$ParaGen = interaction(Data1$Genotype, Data1$Para)
Model1 = aov(IP ~ ParaGen, data=Data1)

Emm1 = emmeans(Model1, specs = ~ParaGen)
Emm1

CSxVT_DC = c(1,0,0,0,0,0)
ShixCS_DC = c(0,1,0,0,0,0)
ShixVT_DC = c(1,0,0,0,0,0)
CSxVT_NP = c(0,0,0,1,0,0)
ShixCS_NP = c(0,0,0,0,1,0)
ShixVT_NP = c(0,0,0,0,0,1)

Ctrl_DC = (CSxVT_DC + ShixCS_DC)/2
Ctrl_NP = (CSxVT_NP + ShixCS_NP)/2

Comp1 = contrast(Emm1, method = list('Ctrl vs mutant DC' = Ctrl_DC - ShixVT_DC,
                             'Ctrl vs mutant NP' = Ctrl_NP - ShixVT_NP))
Comp1

# Test Od Negpat

DataNP=subset (Data1, Para == "Negative Patterning")

aovNP1 = aov(data= DataNP, IP~Genotype + OdTest + Device)
aovNP2 = aov(data= DataNP, IP~Genotype * OdTest + Device)
aovNP3 = aov(data= DataNP, IP~Genotype + OdTest)
aovNP4 = aov(data= DataNP, IP~Genotype * OdTest)

model.set = list(aovNP1, aovNP2, aovNP3, aovNP4)
model.names = c('Full without interaction', "Full with interaction", 
                "Simple without interaction", "Simple with interaction")
aictab(model.set, modnames = model.names) #Model Simple without interaction is a better fit
summary (aovNP1) # Genotype effect : F = 5.132, DF = 2,44 p=0.00992 ;  Od effect :DF = 1,44 , F = 0.002, p=0.966

PH_NP = TukeyHSD(aovNP1)
plot(PH_NP) # VTxShi significantly different from both the controls
print(PH_NP)

# Classic aov for DC and NF

DataDC = subset (Data1, Para == "Differential Conditioning")

aovDC1 = aov(data = DataDC, IP~Genotype+Device)
aovDC2 = aov(data = DataDC, IP~Genotype)
model.set = list(aovDC1, aovDC2)
model.names = c('Full' ,"Simple")
aictab(model.set, modnames = model.names)

summary(aovDC2) # DF = 2,33, F = 2.578, p=0.09

EmmDC = emmeans(aovDC2, specs = ~Genotype)
EmmDC

CSxVT = c(1,0,0)
ShixCS = c(0,1,0)
ShixVT = c(0,0,1)

Ctrl = (CSxVT + ShixCS) /2

CompDC = contrast(EmmDC, method = list('Ctrl1 vs mutant' = CSxVT - ShixVT,
                                       'Ctrl2 vs mutant' = ShixCS - ShixVT), 
                  adjust="Holm")
CompDC

DataNF = subset (Data1, Para == "Negative Featuring")

aovNF = aov(data = DataNF, IP~Genotype)
summary(aovNF) # DF = 2, 48, F = 7.711, p=0.00125

PH_NF = TukeyHSD(aovNF)
plot(PH_NF) # VTxShi significanlty different from both the controls


Data1 = DataFig1

Data1$ParaCond = interaction (Data1$Para, Data1$Cond)

aov1 = aov(data=Data1, IP ~ Cond + Para + Para:Cond + OdTest + Device)
aov2 = aov(data=Data1, IP ~ Cond + Para + Para:Cond + Device)
aov3 = aov(data=Data1, IP ~ Cond + Para + Para:Cond + OdTest)
aov4 = aov(data=Data1, IP ~ Cond + Para + Para:Cond)


model.set = list(aov1, aov2, aov3, aov4)
model.names = c('Full', 'Odor only', 'Device only', 'simple')
aictab(model.set, modnames = model.names)

Anova(aov1, type=3)



#### Fig2-related stats ####

DataPP = subset (Data2, Para == "Positive Patterning")

aovPP1 = aov(data= DataPP, IP~Genotype + OdTest)
aovPP2 = aov(data= DataPP, IP~Genotype * OdTest)

model.set = list(aovPP1, aovPP2)
model.names = c('without interaction', "with interaction")
aictab(model.set, modnames = model.names) #Model without interaction is a better fit
summary (aovPP1) # Genotype effect : DF = 2,38 , F = 1.211, p = 0.309 
                  #; Od effect : DF = 1,38 , F = 0.298 , p=0.589

DataPF = subset (Data2, Para == "Positive Featuring")

aovPF = aov(data = DataPF, IP~Genotype)
summary(aovPF) # Genotype effect: DF = 2,45 , F= 4.924, p= 0.0116
PH_PF = TukeyHSD(aovPF)
plot(PH_PF) # Posthoc shows a difference between ShixCS & ShixVT only.

DataSS = subset(Data2, Para == "Similar Stimuli")

aovSS = aov(data = DataSS, IP~Genotype)
summary(aovSS) # Genotype effect: DF = 2,33, F=1.202, p=0.313

#### Negative vs Positive Patt ####

DataFeat = subset(Data1, Data1$Type == 'Featuring')
DataPatt = subset(Data1, Data1$Type == 'Patterning')

DataCtrlPatt = subset(DataPatt, DataPatt$Cond =='Ctrl')

aovCtrl = aov(data=DataCtrlPatt, IP ~ Genotype + Sens + Device )
anova(aovCtrl)


aovPatt_Cond = aov(data= DataPatt, IP ~ Cond + Sens + Cond:Sens + Device)
aovPatt_Gen = aov(data= DataPatt, IP ~ Genotype + Sens + Genotype:Sens + Device)
aovPatt_CondGen_Full = aov(data= DataPatt, IP ~ Cond + Genotype + Sens + Cond:Genotype + Cond:Sens + Genotype:Sens + Device)
aovPatt_CondGen_mid = aov(data= DataPatt, IP ~ Cond + Genotype + Sens + Cond:Genotype + Cond:Sens + Device)

model.set = list(aovPatt_Cond, aovPatt_Gen,
                 aovPatt_CondGen_Full, aovPatt_CondGen_mid)
model.names = c('Ctrl pooled',
                'Genotype',
                'Full model', 'Full model no interaction')
aictab(model.set, modnames = model.names) #Model with device effect is best

anova (aovPatt_Cond)

DataPatt$CondSens = interaction (DataPatt$Cond, DataPatt$Sens)

aovPatt_Emm = aov(data = DataPatt, IP ~ CondSens + Device)

emmPatt = emmeans(object = aovPatt_Emm, specs= ~CondSens)
emmPatt

Ctrl_Neg = c(1,0,0,0)
Mutant_Neg = c(0,1,0,0)
Ctrl_Pos = c(0,0,1,0)
Mutant_Pos = c(0,0,0,1)

Comp = contrast(emmPatt, method = list(
  "NP : Ctrl vs Mutant" = Ctrl_Neg - Mutant_Neg,
  "PP : Ctrl vs Mutant" = Ctrl_Pos - Mutant_Pos,
  "NP vs PP Mutants" = Mutant_Neg - Mutant_Pos), 
  adjust = "bonferroni")

Comp
plot(Comp)

PHPatt = TukeyHSD(aovPatt)
plot(PHPatt)
print(PHPatt)

aovPatt2 = aov(data= DataPatt, IP ~ Genotype * Sens + Device)

summary(aovPatt2)

PHPatt2 = TukeyHSD(aovPatt2)
plot(PHPatt2)
print(PHPatt2)



#### Fig3-related stats ####

DataGAD = subset(Data3, Genotype %in% c("CSxGAD_RNAi","VT43924xGAD_RNAi","VT43924xCS"))

aovGAD_Full_woInt = aov(data=DataGAD, IP~Genotype + OdorsTest + Device + Exp)
aovGAD_Full_Int = aov(data=DataGAD, IP~Genotype * OdorsTest + Device + Exp)
aovGAD_Machine_woInt = aov(data=DataGAD, IP~Genotype + OdorsTest + Device)
aovGAD_Machine_Int = aov(data=DataGAD, IP~Genotype * OdorsTest + Device)
aovGAD_Simple_woInt = aov(data=DataGAD, IP~Genotype + OdorsTest)
aovGAD_Simple_Int = aov(data=DataGAD, IP~Genotype * OdorsTest)


model.set = list(aovGAD_Full_Int, aovGAD_Full_woInt, aovGAD_Machine_Int, aovGAD_Machine_woInt,
                 aovGAD_Simple_Int, aovGAD_Simple_woInt)
model.names = c('Full with interaction', "Full without interaction", "Machine with interaction", 
                "Machine without interaction", "Simple with interaction", "Simple without interaction")
aictab(model.set, modnames = model.names) #Model without interaction is a better fit
summary(aovGAD1) #Genotype effect: DF=2,62 , F = 18.386, p = 5.38e-07 ; OdTest effect : Df=1,62, F=5.281, p=0.0249

shapiro.test(aovGAD1$residuals)

PHGAD = TukeyHSD(aovGAD1)
plot(PHGAD) # Genotype : each group is different from the two others. 
print(PHGAD) # Od test : better scores for OvOB than BvOB, same genotype effect.

DataTBH = subset(Data3, Genotype %in% c("CSxTBH_RNAi","VT43924xTBH_RNAi","VT43924xCS"))

aovTBH1 = aov(data= DataTBH, IP~ Genotype + OdorsTest + Device)
aovTBH2 = aov(data= DataTBH, IP~ Genotype * OdorsTest + Device)

model.set = list(aovTBH1, aovTBH2)
model.names = c('without interaction', "with interaction")
aictab(model.set, modnames = model.names) #Model without interaction is a better fit
summary (aovTBH1) #Genotype effect: DF=2,63 , F = 2.046, p = 0.138 ; OdTest effect : Df=1,63, F=11.282, p=0.00133

shapiro.test(aovTBH1$residuals)

PHTBH = TukeyHSD(aovTBH1)
plot(PHTBH) # Genotype : no effect whatsoever
print(PHTBH) # Od test : OvOB gives better scores than BvOB overall, but same genotype effect in both cases.

#### Fig4-related stats ####

Data4$Genotype = as.factor(DataFull$Genotype)

Model4_1 = lmer(data= Data4, IP~ Cond * NbCycle + (1|Device) + (1|Exp))


Anova(Model4_1)
report(Model4_1)


#### Fig5-related stats ####

Data_CSplus = subset(Data5, Data5$Para == "CS+_Bloc" )
Data_CSmin = subset(Data5, Data5$Para == "CS-_Bloc")

aov5_total = aov(data=Data5, IP ~ Genotype * Para + OdorsTest)
summary(aov5_total)


aov5_plus_simple = aov(data=Data_CSplus, IP~Genotype + OdorsTest)
aov5_plus_total = aov(data=Data_CSplus, IP)
summary(aov5_plus)

aov5_min_simple = aov(data=Data_CSmin, IP ~ Genotype + OdorsTest)
aov5_min_simpleInt = aov(data=Data_CSmin, IP ~ Genotype * OdorsTest)
aov5_min_total = aov(data=Data_CSmin, IP ~ Genotype + OdorsTest + Device + Exp)
aov5_min_totalInt = aov(data=Data_CSmin, IP ~ Genotype * OdorsTest + Device + Exp)
aov5_min_Device = aov(data=Data_CSmin, IP ~ Genotype + OdorsTest + Device)
aov5_min_DeviceInt = aov(data=Data_CSmin, IP ~ Genotype * OdorsTest + Device)
aov5_min_Exp = aov(data=Data_CSmin, IP ~ Genotype + OdorsTest + Exp)
aov5_min_ExpInt = aov(data=Data_CSmin, IP ~ Genotype * OdorsTest + Exp)

model.set = list(aov5_min_simple, aov5_min_simpleInt, aov5_min_total, aov5_min_totalInt,
                 aov5_min_Device, aov5_min_DeviceInt, aov5_min_Exp, aov5_min_ExpInt)
model.names = c('simple', "simple with interaction", "total", "total with interaction",
                'device', 'device with interaction', 'exp', 'exp with interaction')
aictab(model.set, modnames = model.names) #Model without interaction is a better fit

summary(aov5_min_DeviceInt)

PHmin = TukeyHSD(aov5_min_DeviceInt)

plot(PHmin)

summary(aov5)

#### Overall Model ####

DataFull$Genotype = as.factor(DataFull$Genotype)

DataFull = subset(DataFull, DataFull$Type != "Featuring")

Model_full = aov(data= DataFull, IP~ Genotype * Strat + Para + Type + Device)

anova(Model_full)
