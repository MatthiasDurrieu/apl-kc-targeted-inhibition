rm(list=ls())

options(na.action = "na.pass")

aov1 = aov(data = Data1, IP ~ Cond * Sens + Type + Device )

summary(aov1)

PH1 = TukeyHSD(aov1)
plot(PH1)
print(PH1)

aov2 = aov(data = Data1, IP ~ Genotype * Sens + Type + Device)

summary(aov2)
PH2 = TukeyHSD(aov2)
plot(PH2)

print(PH2)

DataFeat = subset(Data1, Data1$Type == 'Featuring')
DataPatt = subset(Data1, Data1$Type == 'Patterning')

AovFeat = aov(data = DataFeat, IP ~ Cond * Sens + Device)

summary(AovFeat)
PHFeat = TukeyHSD(AovFeat)
plot(PHFeat)
print(PHFeat)

aovPatt = aov(data= DataPatt, IP ~ Cond * Sens + Device)

summary(aovPatt)

PHPatt = TukeyHSD(aovPatt)
plot(PHPatt)
print(PHPatt)

aovPatt2 = aov(data= DataPatt, IP ~ Genotype * Sens + Device)

summary(aovPatt2)

PHPatt2 = TukeyHSD(aovPatt2)
plot(PHPatt2)
print(PHPatt2)
