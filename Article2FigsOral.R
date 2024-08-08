rm(list=ls())

quartz() #Open a graphic interface

library(ggplot2)
library(ggsignif)
library(ggpubr) # extension for additional themes
library(ggthemes) # same
library(gridExtra) # extension for multi figures
library(cowplot) # same
library(magrittr)

#### Fig 1 : DC/NF/NP APL blocked during conditioning ####

Data1$Genotype=factor((Data1$Genotype), levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), ordered= TRUE)
Data1$Para=factor((Data1$Para), levels=c('Differential Conditioning', 'Negative Featuring', 'Negative Patterning'), ordered= TRUE)

ggplot(Data1) +
 aes(x = Genotype, y = IP) +
 geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, fill = c("gray75","white","gray45","gray75","white","gray45","gray75","white","gray45")) +
 theme_bw(base_size=24)+ # Base size changes every written element on the plot
 facet_wrap(vars(Para), scales = "free_x", strip.position = "top") +
 geom_point(aes(shape= OdTest, group=Genotype, color= OdTest),position=position_jitter(width=0.1), size=3, stroke=0.75) + # Stroke = point thickness
 scale_shape_manual(values = c(5, 1, 2), name = "Odors tested", breaks=c("OvB", "OvOB", "BvOB"), labels=c("O vs.B","O vs.OB", "B vs.OB")) +
 scale_color_manual(values = c('black', 'black', 'red'), name = "Odors tested", breaks=c("OvB", "OvOB", "BvOB"), labels=c("O vs.B","O vs.OB", "B vs.OB")) +
 theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)) +
 labs(x = "Genotype", y = "Corrected Performance Index (PI)",title="") +
 geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

#### Fig 1 _ Alt : DC/NP APL blocked during conditioning ####

Data1 = subset(Data1, Data1 $Para !="Negative Featuring")
Data1$Genotype=factor((Data1$Genotype), 
                      levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), 
                      ordered= TRUE)
Data1$Para=factor((Data1$Para), levels=c('Differential Conditioning', 
                                         'Negative Patterning'), 
                  ordered= TRUE)

annotation1 = data.frame(Para=c("Differential Conditioning", 
                                "Negative Patterning", "Negative Patterning"),
                           start=c("ShiXIIIxCS", "ShiXIIIxCS", "ShiXIIIxVT43924"),
                           end=c("CSxVT43924", "ShiXIIIxVT43924", "CSxVT43924"),
                           y=c(1.6, 0.8, 0.9),
                           label=c("n.s", "*", "*"),
                           tipLengths=c(0, 0.08, 0.12))

ggplot(Data1) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("gray75","white","gray45","gray75","white","gray45")) +
  coord_cartesian(ylim=c(-0.3, 1.8)) +
  theme_bw(base_size=20)+ # Base size changes every written element on the plot
  
  geom_point(aes(shape= OdTest, group=Genotype, color= OdTest),
             position=position_jitter(width=0.1), size=2, stroke=0.75) + # Stroke = point thickness
  scale_shape_manual(values = c(5, 1, 2), name = "Odors tested", 
                     breaks=c("OvB", "OvOB", "BvOB"), 
                     labels=c("O vs.B","O vs.OB", "B vs.OB")) +
  scale_color_manual(values = c('black', 'black', 'red'), name = "Odors tested", 
                     breaks=c("OvB", "OvOB", "BvOB"), 
                     labels=c("O vs.B","O vs.OB", "B vs.OB")) +
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), 
        axis.text.y = element_text(face="bold",size=20)) +
  labs(x = "Genotype", y = "Relative Performance Index (PI)",title="") +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=2)+
  geom_signif(data=annotation1,
              aes(xmin=start, xmax=end, annotations=label, y_position=y,
                  tip_length = tipLengths), vjust = c(-0.2,0,0,0.4,0.4,0.4,0.4,0.4,0.4),
              manual=TRUE, size=0.8, textsize = c(8,8,8,14,14,14,14,14,14)) +
  facet_wrap(~Para, scales = "free_x", strip.position = "top")


#### Fig 2 : Similar Stimuli, PF, PP controls, block during conditioning ####

Data2$Genotype=factor((Data2$Genotype), levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), ordered= TRUE)
Data2$Para=factor((Data2$Para), levels=c('Similar Stimuli', 'Positive Featuring', 'Positive Patterning'), ordered= TRUE)

ggplot(Data2) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, fill = c("gray75","white","gray45","gray75","white","gray45","gray75","white","gray45")) +
  theme_bw(base_size=24)+ # Base size changes every written element on the plot
  facet_wrap(vars(Para), scales = "free_x", strip.position = "top") +
  labs(x = "Genotype", y = "Corrected Performance Index (PI)",title="")+
  theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)) +
  geom_point(aes(shape= OdTest, group=Genotype, color= OdTest),position=position_jitter(width=0.1), size=3, stroke=0.75) + # Stroke = point thickness
  scale_shape_manual(values = c(5, 1, 2), name = "Odors tested", breaks=c("OvsO'", "OvOB", "BvOB"), labels=c("O vs.O'","O vs.OB", "B vs.OB")) +
  scale_color_manual(values = c('black', 'black', 'red'), name = "Odors tested", breaks=c("OvsO'", "OvOB", "BvOB"), labels=c("O vs.O'","O vs.OB", "B vs.OB")) +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

#### Fig 2 _ Alt : Similar Stimuli, PP controls, block during conditioning ####

Data2 = subset(Data2, Data2 $Para !="Positive Featuring")
Data2$Genotype=factor((Data2$Genotype), 
                      levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), 
                      ordered= TRUE)
Data2$Para=factor((Data2$Para), 
                  levels=c('Similar Stimuli', 'Positive Patterning'), 
                  ordered= TRUE)

annotation2 = data.frame(Para=c("Similar Stimuli", "Positive Patterning"),
                         start=c("ShiXIIIxCS", "ShiXIIIxCS"),
                         end=c("CSxVT43924", "CSxVT43924"),
                         y=c(1.1, 1.3),
                         label=c("n.s", "n.s"),
                         tipLengths=c(0, 0))

annotation2$Para = factor((annotation2$Para),
                          ordered = TRUE)

ggplot(Data2) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("gray75","white","gray45","gray75","white","gray45")) +
  coord_cartesian(ylim=c(-0.1,1.4)) +
  theme_bw(base_size=20) + # Base size changes every written element on the plot
  labs(x = "Genotype", y = "Corrected Performance Index (PI)",title="") +
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), 
        axis.text.y = element_text(face="bold",size=20)) +
  geom_point(aes(shape= OdTest, group=Genotype, color= OdTest),
             position=position_jitter(width=0.1), size=2, stroke=0.75) + # Stroke = point thickness
  scale_shape_manual(values = c(5, 1, 2), name = "Odors tested", 
                     breaks=c("OvsO'", "OvOB", "BvOB"), 
                     labels=c("O vs.O'","O vs.OB", "B vs.OB")) +
  scale_color_manual(values = c('black', 'black', 'red'), name = "Odors tested", 
                     breaks=c("OvsO'", "OvOB", "BvOB"), 
                     labels=c("O vs.O'","O vs.OB", "B vs.OB")) +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=2)+
  geom_signif(data=annotation2,
              aes(xmin=start, xmax=end, annotations=label, y_position=y,
                  tip_length = tipLengths), vjust = -0.2,
              manual=TRUE, size=0.8, textsize = 8) +  
  facet_wrap(vars(Para), scales = "free_x", strip.position = "top")


#### Fig 4 : NF 1C vs 5C blocked during conditioning ####

Data4$Genotype = factor(Data4$Genotype, levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), ordered= TRUE)

ggplot(Data4) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("gray75","white","gray45", "gray75","white","gray45")) +
  labs(x = "Genotype", y = "Corrected Performance Index (PI)",title="")+
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), 
        axis.text.y = element_text(face="bold",size=20)) +
  geom_point(shape=1, aes(group=`Genotype`),position=position_jitter(width=0.1), size=3) +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=2) +
  facet_wrap(~NbCycle, scales = "free_x", strip.position = "top") +
  theme_bw(base_size=20)+ # Base size changes every written element on the plot
  theme(panel.border=element_blank())


### Fig 5 : NP CS+/CS- separation

Data5$Genotype=factor((Data5$Genotype), levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), ordered= TRUE)

ggplot(Data5) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, fill = c("gray75","white","gray45","gray75","white","gray45")) +
  coord_cartesian(ylim=c(-0.4, 1.2)) +
  scale_y_continuous(breaks=seq(-0.4, 1.2,0.2), labels=scales::number_format(accuracy=0.1)) +
  scale_x_discrete(labels=c("ShiXIIIxCS" = "UAS only", "ShiXIIIxVT43924" = "UAS-Gal4",
                            "CSxVT43924" = "Gal4 only"))+
  theme_classic(base_size=26)+ # Base size changes every written element on the plot
  facet_wrap(vars(Para), scales = "free_x", strip.position = "top") +
  geom_point(aes(shape= OdorsTest, group=Genotype, color= OdorsTest),position=position_jitter(width=0.1), size=2, stroke=0.75) + # Stroke = point thickness
  scale_shape_manual(values = c(16, 17), name="Odors tested", breaks=c("OvOB", "BvOB"), labels =c ("O vs.OB", "B vs.OB")) +
  scale_color_manual(values = c('black', 'black'), name="Odors tested", breaks=c("OvOB", "BvOB"), labels =c ("O vs.OB", "B vs.OB")) +
  theme(plot.title= element_text(hjust =0.5),axis.text.x= element_text(face="bold",size=18, angle = 45, hjust = 1, 
                                                                       color=c("black", "red", "black")), axis.text.y = element_text(face="bold",size=20)
        , legend.position = 'none') +
  labs(x = "", y = "Performance Index (PI)",title="") +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=2)

#### Fig1 Full Behaviour Fig ####

DataFull$Genotype=factor((DataFull$Genotype), 
                         levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), 
                         ordered= TRUE)
DataFull$Para=factor((DataFull$Para), levels=c('Differential Conditioning', 
                                               'Negative Featuring',
                                               'Negative Patterning',
                                               'Positive Featuring',
                                               'Positive Patterning',
                                               'Similar Stimuli'), 
                     ordered= TRUE)

annotations = data.frame(Para=c("Differential Conditioning", 
                                "Negative Featuring", "Negative Featuring", 
                                "Negative Patterning", "Negative Patterning", 
                                "Positive Featuring", 
                                "Positive Patterning", 
                                "Similar Stimuli"), 
                         start=c("ShiXIIIxCS", 
                                 "ShiXIIIxCS", "ShiXIIIxVT43924",
                                 "ShiXIIIxCS", "ShiXIIIxVT43924",
                                 "ShiXIIIxCS",
                                 "ShiXIIIxCS",
                                 "ShiXIIIxCS"),
                         end=c("CSxVT43924", 
                               "ShiXIIIxVT43924", "CSxVT43924",
                               "ShiXIIIxVT43924", "CSxVT43924",
                               "ShiXIIIxVT43924",
                               "CSxVT43924",
                               "CSxVT43924"),
                         y=c(1.6, 
                             1.5, 1.7,
                             0.8, 0.9,
                             1.6,
                             1.5,
                             1.4),
                         label=c("n.s", 
                                 "*", "**",
                                 "*","*",
                                 "**",
                                 "n.s",
                                 "n.s"),
                         tipLengths=c(0,
                                      0.03, 0.01,
                                      0.08, 0.12,
                                      0.03,
                                      0,
                                      0))

Plt_Fig1 = ggplot(DataFull) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("gray75","white","gray45",
                        "gray75","white","gray45",
                        "gray75","white","gray45",
                        "gray75","white","gray45",
                        "gray75","white","gray45",
                        "gray75","white","gray45")) +
  coord_cartesian(ylim=c(-0.3, 2)) +
  theme_bw(base_size=20)+ # Base size changes every written element on the plot
  
  geom_point(aes(shape= OdTest, group=Genotype, color= OdTest),
             position=position_jitter(width=0.1), size=2, stroke=0.75) + # Stroke = point thickness
  scale_shape_manual(values = c(5, 1, 2, 9), name = "Odors tested", 
                     breaks=c("OvB", "OvOB", "BvOB", "OvsO'"), 
                     labels=c("O vs.B","O vs.OB", "B vs.OB", "O vs. O' ")) +
  scale_color_manual(values = c('black', 'black', 'red', "black"), name = "Odors tested", 
                     breaks=c("OvB", "OvOB", "BvOB", "OvsO'"), 
                     labels=c("O vs.B","O vs.OB", "B vs.OB", "O vs. O' ")) +
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=16, angle = 45, hjust = 1), 
        axis.text.y = element_text(face="bold",size=14)) +
  labs(x = "Genotype", y = "Relative Performance Index (PI)",title="") +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=2)+
  geom_signif(data=annotations,
   aes(xmin=start, xmax=end, annotations=label, 
       y_position=y, tip_length = tipLengths), 
   vjust = c(-0.2,0,0, # DC
             0.4,0.4,0.4,0.4,0.4,0.4, # NF
             0.4,0.4,0.4,0.4,0.4,0.4,#NP
             0.4,0,0, # PF
             -0.2,0,0, # PP
             -0.2,0,0), #SS
   textsize = c(6,6,6,
                10,10,10,10,10,10,
                10,10,10,10,10,10,
                10,10,10,
                6,6,6,
                6,6,6),
   manual=TRUE, size=0.5) +
  facet_wrap(~Para, scales = "free_x", strip.position = "top",
             ncol=2)

Plt_Fig1


#### Fig3 : Part 1 : Effect of APL NF 1C vs 5C ####

DataFig3_1$Genotype=factor((DataFig3_1$Genotype), 
                      levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), 
                      ordered= TRUE)

DataFig3_1$NbCycle = factor((DataFig3_1$NbCycle),
                          levels=c("1 cycle", "5 cycles"),
                          ordered = TRUE)

annotation3_1 = data.frame(NbCycle=c("1 cycle",                                   # This should have the same name as the face defining factor
                                "5 cycles", "5 cycles"),
                         start=c("ShiXIIIxCS", "ShiXIIIxCS", "ShiXIIIxVT43924"),
                         end=c("CSxVT43924", "ShiXIIIxVT43924", "CSxVT43924"),
                         y=c(1.6, 1.5, 1.7),
                         label=c("n.s", "*", "**"),
                         tipLengths=c(0, 0.05, 0.03))

Plt_Fig3_1 = ggplot(DataFig3_1) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("gray75","white","gray45",
                        "gray75","white","gray45")) +
  coord_cartesian(ylim=c(-0.3, 2)) +
  theme_bw(base_size=20)+ # Base size changes every written element on the plot
  
  geom_point(shape=1, aes(group=`Genotype`),position=position_jitter(width=0.1),
             size=2) +
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=16, angle = 45, hjust = 1), 
        axis.text.y = element_text(face="bold",size=14)) +
  labs(x = "Genotype", y = "Relative Performance Index (PI)",
       title="Effect of APL silencing \n on Negative Featuring repetition") +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=2)+
  geom_signif(data=annotation3_1,
              aes(xmin=start, xmax=end, annotations=label, y_position=y,
                  tip_length = tipLengths), 
              vjust = c(-0.2,0,0,0.4,0,0,0.4,0,0),
              manual=TRUE, size=0.8, 
              textsize = c(8,8,8,14,14,14,14,14,14)) +
  facet_wrap(~NbCycle, scales = "free_x", strip.position = "top")

Plt_Fig3_1

#### Version with only 1 Cycle ####

DataFig3_1_1C = subset(DataFig3_1, DataFig3_1$NbCycle=="1 cycle")

DataFig3_1_1C$Genotype=factor((DataFig3_1_1C$Genotype), 
                           levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), 
                           ordered= TRUE)

annotation3_1 = data.frame(
                           start=c("ShiXIIIxCS"),
                           end=c("CSxVT43924"),
                           y=c(1.6),
                           label=c("n.s"),
                           tipLengths=c(0))

Plt_Fig3_1_1C = ggplot(DataFig3_1_1C) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("gray75","white","gray45")) +
  coord_cartesian(ylim=c(-0.4, 1.7)) +
  scale_y_continuous(breaks=seq(-0.4, 1.7,0.2), labels=scales::number_format(accuracy=0.1)) +
  scale_x_discrete(labels=c("ShiXIIIxCS" = "UAS only", "ShiXIIIxVT43924" = "UAS-Gal4",
                            "CSxVT43924" = "Gal4 only"))+
  theme_classic(base_size=20)+ # Base size changes every written element on the plot
  
  geom_point(shape=16, aes(group=`Genotype`),position=position_jitter(width=0.1),
             size=2) +
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=18, angle = 45, hjust = 1, color=c("black", "red", "black")), 
        axis.text.y = element_text(face="bold",size=20)) +
  labs(x = "", y = "Performance Index (PI)",
       title="") +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1.5)
  #geom_signif(data=annotation3_1,
   #           aes(xmin=start, xmax=end, annotations=label, y_position=y,
    #              tip_length = tipLengths), 
     #         vjust = c(-0.2,0,0),
      #        manual=TRUE, size=0.8, 
       #       textsize = c(8,8,8)) 

Plt_Fig3_1_1C

#### Fig3, Part 2 : Effect of APL on CS+ vs CS- blocking ####

DataFig3_2$Genotype=factor((DataFig3_2$Genotype), 
                         levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), 
                         ordered= TRUE)

DataFig3_2$PhaseBloc = factor((DataFig3_2$PhaseBloc),
                          levels=c("CSminus_Bloc", "CSplus_Bloc"),
                          ordered = TRUE)

annotation3_2 = data.frame(PhaseBloc=c("CSminus_Bloc", "CSminus_Bloc",                                   # This should have the same name as the face defining factor
                                     "CSplus_Bloc"),
                           start=c("ShiXIIIxCS", "ShiXIIIxVT43924", "ShiXIIIxCS"),
                           end=c("ShiXIIIxVT43924", "CSxVT43924", "CSxVT43924"),
                           y=c(1.2, 1.1, 1.2),
                           label=c("**", "*", "n.s"),
                           tipLengths=c(0.03, 0.03, 0.03))

Plt_Fig3_2 = ggplot(DataFig3_2) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("gray75","white","gray45",
                        "gray75","white","gray45")) +
  coord_cartesian(ylim=c(-0.3, 1.6)) +
  theme_bw(base_size=20)+ # Base size changes every written element on the plot
  
  geom_point(aes(shape= OdTest, group=Genotype, color= OdTest),
             position=position_jitter(width=0.1), size=2, stroke=0.75) + # Stroke = point thickness
  scale_shape_manual(values = c(1, 2), name="Odors tested", 
                     breaks=c("OvOB", "BvOB"), 
                     labels =c ("O vs.OB", "B vs.OB")) +
  scale_color_manual(values = c('black', 'red'), name="Odors tested",
                     breaks=c("OvOB", "BvOB"), 
                     labels =c ("O vs.OB", "B vs.OB")) +
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=16, angle = 45, hjust = 1), 
        axis.text.y = element_text(face="bold",size=14)) +
  labs(x = "Genotype", y = "Relative Performance Index (PI)",
       title="Effect of APL silencing during \n Negative Patterning CS- / CS+") +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=2)+
  geom_signif(data=annotation3_2,
              aes(xmin=start, xmax=end, annotations=label, y_position=y,
                  tip_length = tipLengths), 
              vjust = c(0.4,0,0.4,0.4,0,0,-0.2,0,0),
              manual=TRUE, size=0.8, 
              textsize = c(14,8,8,14,8,8,8,14,14)) +
  facet_wrap(~PhaseBloc, scales = "free_x", strip.position = "top")

Plt_Fig3_2

grid.arrange(Plt_Fig3_1, Plt_Fig3_2, ncol=1)

#### Figure 4, part 1 : Gad and Tbh Test ####

DataFig4_1 <- read_excel("G:/MyDrive/These/Article 2/Data n Stats/FigArt2.xlsx", sheet = "GadTbh")

DataFig4_1$Genotype=factor((DataFig4_1$Genotype), 
                        levels=c('CSxGAD_RNAi', 'VT43924xGAD_RNAi', 'VT43924xCS', 'VT43924xTBH_RNAi', 'CSxTBH_RNAi'), ordered= TRUE)

annotation4_1 = data.frame(start=c("CSxGAD_RNAi", "VT43924xGAD_RNAi", 
                                   "CSxGAD_RNAi", "VT43924xCS"),
                           end=c("VT43924xGAD_RNAi", "VT43924xCS", 
                                 "VT43924xCS", "CSxTBH_RNAi"),
                           y=c(0.6, 0.8, 1, 1.1),
                           label=c("**", "**","**", "n.s"),
                           tipLengths=c(0.05, 0.03, 0.03, 0))

PltFig4_1 = ggplot(DataFig4_1) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("lightgoldenrod1","goldenrod1","gray75","limegreen","palegreen")) +
  theme_classic(base_size=26)+ # Base size changes every written element on the plot
  labs(x = "", y = "Performance Index (PI)",title="")+
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=18, angle = 45, hjust = 1, color=c("black", "red", "black", "red", "black")), 
        axis.text.y = element_text(face="bold",size=20),
        legend.direction = "vertical", legend.box="vertical", legend.position = "none") +
  coord_cartesian(ylim=c(-0.8, 1.2)) +
  scale_y_continuous(breaks=seq(-0.8, 1.2,0.2), labels=scales::number_format(accuracy=0.1)) +
  scale_x_discrete(labels=c("CSxGAD_RNAi" = "Gad Control", "VT43924xGAD_RNAi" = "Gad Rnai",
                            "VT43924xCS" = "Gal4 Control", "VT43924xTBH_RNAi" = "Tbh Rnai",
                            "CSxTBH_RNAi" = "Tbh Control"))+
  geom_point(aes(shape= OdorsTest, group=Genotype, color= OdorsTest),
             position=position_jitter(width=0.1), size=2, stroke=0.75) + # Stroke = point thickness
  scale_shape_manual(values = c(16, 17), name="Odors tested", 
                     breaks=c("OvOB", "BvOB"), labels =c ("O vs.OB", "B vs.OB")) +
  scale_color_manual(values = c('black', 'black'), 
                     name="Odors tested", breaks=c("OvOB", "BvOB"), 
                     labels =c ("O vs.OB", "B vs.OB")) +
  
  
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1.5)

PltFig4_1

DataD2NF = subset(DataD2, DataD2$Para=="NegativeFeaturing")
DataD2NF$Genotype=factor(DataD2NF$Genotype,
                         levels = c("26001xCS",
                                    "26001xVT43924",
                                    "CSxVT43924",
                                    "50621xVT43924",
                                    "50621xCS"),
                         ordered=TRUE)

Annotations_D2 = data.frame(start=c(0.7,1,1.3),
                            end=c(1.7,2,2.3),
                            y=c(1.7,1.7,1.7),
                            Genotype = c("26001xCS","CSxVT43924","50621xCS"),
                            labs=c("","**",""),
                            tips = c(0.2,0.2,0.4,0.03,0.18,0.19)
                            )


DataD2NF$GenCycle = interaction (DataD2NF$Genotype, DataD2NF$NbCycle)

PltFig4_2 = ggplot(DataD2NF) +
  aes(x = NbCycle, y = IP, fill=Genotype) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               
               position = position_dodge2(1)) +
  coord_cartesian(ylim=c(-0.6, 1.8)) +
  scale_y_continuous(breaks=seq(-0.6, 1.8,0.2), labels=scales::number_format(accuracy=0.1)) +
  scale_fill_manual(values = c("rosybrown1","brown1","gray75","dodgerblue1","lightskyblue1"),
                    labels = c("RNAi1 control", "RNAi1", "Gal4 control", "Rnai2", "Rnai2 control"))+
  theme_classic(base_size=26)+ # Base size changes every written element on the plot
  labs(x = "", y = "Performance Index (PI)",title="")+
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=20, angle = 45, hjust = 1), 
        axis.text.y = element_text(face="bold",size=18),
        legend.text = element_text(color = c("black", "red", "black", "red", "black"))) +
  coord_cartesian(ylim=c(-0.7, 2)) +
  geom_point(shape=16, aes(group=Genotype), 
             #position=position_dodge(width = 0.75),
             position=position_jitterdodge(dodge.width = 0.75, jitter.width = 0.1),
             size=2) +
  
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1.5)
  #facet_wrap(~NbCycle, scales = "free_x", strip.position = "top")

PltFig4_2

Annotations_D2 = data.frame(start=c(0.7,1,1.3),
                            end=c(1.7,2,2.3),
                            y=c(1.7,1.7,1.7),
                            Genotype = c("26001xCS","CSxVT43924","50621xCS"),
                            labs=c("","**",""),
                            tips = c(0.2,0.2,0.4,0.03,0.18,0.19)
)


DataD2DC = subset(DataFig4_2, DataFig4_2$Para=="DifferentialConditioning")

DataD2DC$GenCycle = interaction (DataD2DC$Genotype, DataD2DC$NbCycle)

PltFigD2_DC = ggplot(DataD2DC) +
  aes(x = NbCycle, y = IP, fill=Genotype) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               
               position = position_dodge2(1)) +
  scale_fill_manual(values = c("rosybrown1","brown1","gray75","dodgerblue1","lightskyblue1"))+
  theme_bw(base_size=24)+ # Base size changes every written element on the plot
  labs(x = "Genotype", y = "Corrected Performance Index (PI)",title="")+
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), 
        axis.text.y = element_text(face="bold",size=20)) +
  coord_cartesian(ylim=c(-0.7, 2)) +
  geom_point(shape=1, aes(group=Genotype), 
             #position=position_dodge(width = 0.75),
             position=position_jitterdodge(dodge.width = 0.75, jitter.width = 0.1),
             size=2) +
  geom_signif(data=Annotations_D2,
              aes(xmin=start[1], xmax=end[1], annotations=labs[1], y_position=y[1]),
              manual = TRUE,
              tip_length = c(0.13,0.02)) +
  geom_signif(data=Annotations_D2,
              aes(xmin=start[2], xmax=end[2], annotations=labs[2], y_position=y[2]),
              manual = TRUE,
              tip_length = c(0.3,0.12),
              textsize = 8) +
  geom_signif(data=Annotations_D2,
              aes(xmin=start[3], xmax=end[3], annotations=labs[3], y_position=y[3]),
              manual = TRUE,
              tip_length = c(0.13,0.10)) +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=2)
#facet_wrap(~NbCycle, scales = "free_x", strip.position = "top")

PltFigD2_DC
