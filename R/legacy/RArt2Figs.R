rm(list=ls())

quartz()

#### Exemple d'Art1 (pour font et size) ####

STD_Lrn=ggplot(DataSTD) +
        aes(x = NbCycle, y = IP) +
        geom_boxplot(outlier.shape=NA, colour="black", fill = "white", lwd=2, fatten=0.75) +
        coord_cartesian(ylim=c(-0.52, 1.4)) +
        scale_y_continuous(breaks=seq(-0.4,1.4,0.2), labels=scales::number_format(accuracy = 0.1)) +
        theme_hc(base_size=30) +
        labs(x = "Training cycles", y = "Performance Index (PI)",title="Differential Conditioning")+
        #stat_summary(geom="text", label = c(" ","ns"), fun.y=max, vjust=c(0, -0.25),color="black", size=10) + # add labels above boxplots (ex: statistical letters)
        theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=24), axis.text.y = element_text(face="bold",size=20)) +
        geom_point(shape=1, aes(group=NbCycle),position=position_jitter(width=0.1), color="black", size=3, stroke=0.75)+
        geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

#### Standard / Data : DataArt2/ShiBlocCondiSTD(OM)####

library(ggplot2)

ggplot(Data1) +
 aes(x = Genotype, y = IP) +
 geom_boxplot(outlier.shape=NA, fill=c('gray36',"white",'gray76'), lwd=2, fatten=0.75) +
 scale_y_continuous(breaks=seq(-0.4,1.4,0.2), labels=scales::number_format(accuracy = 0.1)) +
 labs( y = "Corrected Performance Index (PI)",title="Differential Conditioning")+
 theme_classic(base_size=30)+
 theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=24), axis.text.y = element_text(face="bold",size=20)) +
 geom_point(shape=1, aes(group=Genotype),position=position_jitter(width=0.1), color="black", size=3, stroke=0.75)+
 geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

#### NF / Data : DataArt2/ShiBlocCondiNF(OB) ####

ggplot(Data2) +
        aes(x = Genotype, y = IP) +
        geom_boxplot(outlier.shape=NA, fill=c('gray36',"white",'gray76'), lwd=2, fatten=0.75) +
        scale_y_continuous(breaks=seq(-0.2,1.6,0.2), labels=scales::number_format(accuracy = 0.1)) +
        labs( y = "Corrected Performance Index (PI)",title="Negative Featuring")+
        theme_classic(base_size=30)+
        coord_cartesian(ylim=c(-0.2, 1.6)) +
        theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=24), axis.text.y = element_text(face="bold",size=20)) +
        geom_point(shape=1, aes(group=Genotype),position=position_jitter(width=0.1), color="black", size=3, stroke=0.75)+
        geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

#### PF / Data : DataArt2/ShiBlocCondiPF(OB) ####

ggplot(DataPF) +
        aes(x = Genotype, y = IP) +
        geom_boxplot(outlier.shape=NA, fill=c('gray36',"white",'gray76'), lwd=2, fatten=0.75) +
        scale_y_continuous(breaks=seq(-0.2,1.6,0.2), labels=scales::number_format(accuracy = 0.1)) +
        labs( y = "Corrected Performance Index (PI)",title="Positive Featuring")+
        theme_classic(base_size=30)+
        theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=24), axis.text.y = element_text(face="bold",size=20)) +
        geom_point(shape=1, aes(group=Genotype),position=position_jitter(width=0.1), color="black", size=3, stroke=0.75)+
        geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

#FeatNeg/FeatPos bloc condi OOB

ggplot(Data2) +
 aes(x = Genotype, y = IP, fill = Genotype) +
 geom_boxplot() +
 scale_fill_hue() +
 theme_minimal() +
 facet_wrap(vars(Para))

#FeatNeg/FeatPos bloc test OOM

ggplot(Data22) +
 aes(x = Genotype, y = IP, fill = Genotype) +
 geom_boxplot() +
 scale_fill_hue() +
 theme_minimal() +
 facet_wrap(vars(Para))


#### NP / Data : DataArt2/ShiBlocCondiNP(OB)####

Data3$Genotype=factor((Data3$Genotype), levels=c('Gal4-only', 'UAS-Gal4', 'UAS-only'), ordered= TRUE)

ggplot(Data3) +
        aes(x = Genotype, y = IP) +
        geom_boxplot(outlier.shape=NA, fill=c('gray36',"white",'gray76'), lwd=2, fatten=0.75) +
        scale_y_continuous(breaks=seq(-0.2,1,0.2), labels=scales::number_format(accuracy = 0.1)) +
        labs( y = "Corrected Performance Index (PI)",title="Negative Patterning")+
        theme_classic(base_size=30)+
        coord_cartesian(ylim=c(-0.2, 1)) +
        theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=24), axis.text.y = element_text(face="bold",size=20)) +
        geom_point(shape=1, aes(group=Genotype),position=position_jitter(width=0.1), color="black", size=3, stroke=0.75)+
        geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

#### PP / Data : DataArt2/ShiBlocCondiPP(OB)####

DataPP$Genotype=factor((Data3$Genotype), levels=c('Gal4-only', 'UAS-Gal4', 'UAS-only'), ordered= TRUE)

ggplot(DataPP) +
        aes(x = Genotype, y = IP) +
        geom_boxplot(outlier.shape=NA, fill=c('gray36',"white",'gray76'), lwd=2, fatten=0.75) +
        scale_y_continuous(breaks=seq(-0.2,1.4,0.2), labels=scales::number_format(accuracy = 0.1)) +
        labs( y = "Corrected Performance Index (PI)",title="Positive Patterning")+
        theme_classic(base_size=30)+
        coord_cartesian(ylim=c(-0.2, 1.4)) +
        theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=24), axis.text.y = element_text(face="bold",size=20)) +
        geom_point(shape=1, aes(group=Genotype),position=position_jitter(width=0.1), color="black", size=3, stroke=0.75)+
        geom_hline(yintercept=0, color="red", linetype=3, lwd=2)



#### Similar Stimuli ####

#ShiXIII

Data4$Genotype=factor((Data4$Genotype), levels=c('Gal4-only', 'UAS-Gal4', 'UAS-only'), ordered= TRUE)

ggplot(Data4) +
        aes(x = Genotype, y = IP) +
        geom_boxplot(outlier.shape=NA, fill=c('gray36',"white",'gray76'), lwd=2, fatten=0.75) +
        scale_y_continuous(breaks=seq(-0.2,1,0.2), labels=scales::number_format(accuracy = 0.1)) +
        labs( y = "Corrected Performance Index (PI)",title="Similar Stimuli")+
        theme_classic(base_size=30)+
        coord_cartesian(ylim=c(-0.2, 1)) +
        theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=24), axis.text.y = element_text(face="bold",size=20)) +
        geom_point(shape=1, aes(group=Genotype),position=position_jitter(width=0.1), color="black", size=3, stroke=0.75)+
        geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

#Gene Ctrl

Data3O = subset(Data5, Data5$OdCond=="A+")
Data1O = subset(Data5, Data5$OdCond=="A'+")
DataB = subset(Data5, Data5$OdCond=="B+")

Data3O$OdTest=factor((Data3O$OdTest), levels=c("A' vs C", "A vs C", "B vs C"), ordered= TRUE)
Data1O$OdTest=factor((Data1O$OdTest), levels=c("A vs C","A' vs C", "B vs C"), ordered= TRUE)
DataB$OdTest=factor((DataB$OdTest), levels=c("A vs C","B vs C","A' vs C"), ordered= TRUE)

library(ggplot2)

ggplot(Data3O) +
        aes(x = OdTest, y = IP) +
        geom_boxplot(outlier.shape=NA, lwd=2, fatten=0.75, fill=c("white", "gray76", "white")) +
        scale_y_continuous(breaks=seq(-0.2,1.2,0.2), labels=scales::number_format(accuracy = 0.1)) +
        labs( y = "Corrected Performance Index (PI)",title="A+")+
        theme_classic(base_size=30)+
        coord_cartesian(ylim=c(-0.2, 1.2)) +
        theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=24), axis.text.y = element_text(face="bold",size=20)) +
        geom_point(shape=1, aes(group=OdTest),position=position_jitter(width=0.1), color="black", size=3, stroke=0.75)+
        geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

ggplot(Data1O) +
        aes(x = OdTest, y = IP) +
        geom_boxplot(outlier.shape=NA, lwd=2, fatten=0.75, fill=c("white", "gray76", "white")) +
        scale_y_continuous(breaks=seq(-0.2,1.2,0.2), labels=scales::number_format(accuracy = 0.1)) +
        labs( y = "Corrected Performance Index (PI)",title="A'+")+
        theme_classic(base_size=30)+
        coord_cartesian(ylim=c(-0.2, 1.2)) +
        theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=24), axis.text.y = element_text(face="bold",size=20)) +
        geom_point(shape=1, aes(group=OdTest),position=position_jitter(width=0.1), color="black", size=3, stroke=0.75)+
        geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

ggplot(DataB) +
        aes(x = OdTest, y = IP) +
        geom_boxplot(outlier.shape=NA, lwd=2, fatten=0.75, fill=c("white", "gray76", "white")) +
        scale_y_continuous(breaks=seq(-0.2,1.2,0.2), labels=scales::number_format(accuracy = 0.1)) +
        labs( y = "Corrected Performance Index (PI)",title="B+")+
        theme_classic(base_size=30)+
        coord_cartesian(ylim=c(-0.2, 1.2)) +
        theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=24), axis.text.y = element_text(face="bold",size=20)) +
        geom_point(shape=1, aes(group=OdTest),position=position_jitter(width=0.1), color="black", size=3, stroke=0.75)+
        geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

ggplot(Data5) +
 aes(x = OdTest, y = IP, fill = OdTest) +
 geom_boxplot() +
 scale_fill_hue() +
 theme_gray() +
 facet_wrap(vars(OdCond))

#### RNAi Gad Tbh : DataArt2/RNAiGAD-TBH ####

DataGad = subset(DataRNAI, DataRNAI$Neuro=="GAD")
DataTbh = subset(DataRNAI, DataRNAI$Neuro=="TBH")

DataGad$Genotype=factor((DataGad$Genotype), levels=c('Gal4-only', 'UAS-Gal4', 'UAS-only'), ordered= TRUE)
DataTbh$Genotype=factor((DataTbh$Genotype), levels=c('Gal4-only', 'UAS-Gal4', 'UAS-only'), ordered= TRUE)

ggplot(DataGad) +
        aes(x = Genotype, y = IP) +
        geom_boxplot(outlier.shape=NA, fill=c('gray36',"white",'gray76'), lwd=2, fatten=0.75) +
        scale_y_continuous(breaks=seq(-0.4,0.8,0.2), labels=scales::number_format(accuracy = 0.1)) +
        labs( y = "Corrected Performance Index (PI)",title="Gad RNAi")+
        theme_classic(base_size=30)+
        coord_cartesian(ylim=c(-0.4, 0.8)) +
        theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=24), axis.text.y = element_text(face="bold",size=20)) +
        geom_point(shape=1, aes(group=Genotype),position=position_jitter(width=0.1), color="black", size=3, stroke=0.75)+
        geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

ggplot(DataTbh) +
        aes(x = Genotype, y = IP) +
        geom_boxplot(outlier.shape=NA, fill=c('gray36',"white",'gray76'), lwd=2, fatten=0.75) +
        scale_y_continuous(breaks=seq(-0.4,0.8,0.2), labels=scales::number_format(accuracy = 0.1)) +
        labs( y = "Corrected Performance Index (PI)",title="Tbh RNAi")+
        theme_classic(base_size=30)+
        coord_cartesian(ylim=c(-0.4, 0.8)) +
        theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=24), axis.text.y = element_text(face="bold",size=20)) +
        geom_point(shape=1, aes(group=Genotype),position=position_jitter(width=0.1), color="black", size=3, stroke=0.75)+
        geom_hline(yintercept=0, color="red", linetype=3, lwd=2)


Data6$Genotype=factor((Data6$Genotype), levels=c('CSxGAD_RNAi', 'VT43924xGAD_RNAi', 'VT43924xCS', 'VT43924xTBH_RNAi', 'CSxTBH_RNAi'), ordered= TRUE)

ggplot(Data6) +
 aes(x = Genotype, y = IP) +
 geom_boxplot(fill = c('white', 'red', 'white', 'blue', 'white')) +
 theme_minimal()




