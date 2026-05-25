rm(list=ls())

library(ggplot2)
library(ggsignif)
library(ggpubr) # extension for additional themes
library(ggthemes) # same
library(gridExtra) # extension for multi figures
library(cowplot) # same
library(magrittr)
library(readxl)
library(viridis)

Data_inhib_KC <- read_excel("~/Google Drive/Thèse/Models/Data_inhib_KC.xlsx")

ggplot(Data_inhib_KC) +
  aes(x = Protocol, y = IP, color=NbCycles) +
  geom_boxplot() +
  labs(y = "Learning Index (LI)", title = "Effect of Kenyon Cells activity through trial repetition")+
  scale_color_viridis(discrete=TRUE)+
  theme_light(base_size = 24)+
  theme(plot.title= element_text(hjust =0.5, size = 30),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)
        , axis.title.y = element_text(size=20), legend.text=element_text(size=20)) +
  #coord_cartesian(ylim=c(-150, 150)) +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1)

Data_blocked_APL <- read_excel("~/Google Drive/Thèse/Models/Data_blocked_APL.xlsx")

ggplot(Data_blocked_APL) +
  aes(x = Protocol, y = IP, color=NbCycles) +
  geom_boxplot() +
  labs(y = "Learning Index (LI)", title = "Effect of Kenyon Cells activity through trial repetition")+
  scale_color_viridis(discrete=TRUE)+
  theme_light(base_size = 24)+
  theme(plot.title= element_text(hjust =0.5, size = 30),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)
        , axis.title.y = element_text(size=20), legend.text=element_text(size=20)) +
  #coord_cartesian(ylim=c(-150, 150)) +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1)

#### Behaviour vs model####
DataFull <- read_excel('~/Google Drive/Thèse/Article 2/Data n Stats/FigArt2.xlsx', sheet = "FullBehaviour")
#DC
DataDC = subset(DataFull, DataFull$Para == 'Differential Conditioning')
DataDC$Genotype=factor((DataDC$Genotype), 
                         levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), 
                         ordered= TRUE)

annotations = data.frame(Para=c("Differential Conditioning"), 
                         start=c("ShiXIIIxCS"),
                         end=c("CSxVT43924"),
                         y=c(1.6),
                         label=c("n.s"),
                         tipLengths=c(0))

Plt_DC = ggplot(DataDC) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("gray75","white","gray45")) +
  coord_cartesian(ylim=c(-0.4, 1.7)) +
  scale_y_continuous(breaks=seq(-0.4, 1.7,0.2), labels=scales::number_format(accuracy=0.1)) +
  scale_x_discrete(labels=c("ShiXIIIxCS" = "UAS only", "ShiXIIIxVT43924" = "UAS-Gal4",
                              "CSxVT43924" = "Gal4 only"))+
  theme_classic(base_size=26)+ # Base size changes every written element on the plot
  
  geom_point(shape= 16, aes(group=Genotype),
             position=position_jitter(width=0.1), size=2, stroke=0.75) + # Stroke = point thickness
  #scale_shape_manual(values = c(5, 1, 2, 9), name = "Odors tested", 
                    # breaks=c("OvB", "OvOB", "BvOB", "OvsO'"), 
                    # labels=c("O vs.B","O vs.OB", "B vs.OB", "O vs. O' ")) +
  #scale_color_manual(values = c('black', 'black', 'red', "black"), name = "Odors tested", 
                    # breaks=c("OvB", "OvOB", "BvOB", "OvsO'"), 
                    # labels=c("O vs.B","O vs.OB", "B vs.OB", "O vs. O' ")) +
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=18, angle = 45, hjust = 1, color=c("black", "red", "black")), 
        axis.text.y = element_text(face="bold",size=20), legend.position='none') +
  labs(x = "", y = "Performance Index (PI)",title="") +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1.5)
  #geom_signif(data=annotations,
   #           aes(xmin=start, xmax=end, annotations=label, 
    #              y_position=y, tip_length = tipLengths), 
     #         vjust = c(-0.2,0,0), #SS
      #        textsize = c(6,6,6),
       #       manual=TRUE, size=0.5)

Plt_DC #Plot window : 1100 x 820

### NF 

DataNF = subset(DataFull, DataFull$Para == 'Negative Featuring')
DataNF$Genotype=factor((DataNF$Genotype), 
                       levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), 
                       ordered= TRUE)

annotations = data.frame(Para=c(
                                "Negative Featuring", "Negative Featuring"), 
                         start=c(
                                 "ShiXIIIxCS", "ShiXIIIxVT43924"),
                         end=c( 
                               "ShiXIIIxVT43924", "CSxVT43924"),
                         y=c( 
                             1.5, 1.7),
                         label=c( 
                                 "*", "**"),
                         tipLengths=c(
                                      0.03, 0.01))

Plt_NF = ggplot(DataNF) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("gray75","white","gray45")) +
  coord_cartesian(ylim=c(-0.4, 1.7)) +
  scale_y_continuous(breaks=seq(-0.4, 1.7,0.2), labels=scales::number_format(accuracy=0.1)) +
  scale_x_discrete(labels=c("ShiXIIIxCS" = "UAS only", "ShiXIIIxVT43924" = "UAS-Gal4",
                            "CSxVT43924" = "Gal4 only"))+
  theme_classic(base_size=26)+ # Base size changes every written element on the plot
  
  geom_point(aes(shape= OdTest, group=Genotype, color= OdTest),
             position=position_jitter(width=0.1), size=2, stroke=0.75) + # Stroke = point thickness
  scale_shape_manual(values = c(5, 16, 2, 9), name = "Odors tested", 
                     breaks=c("OvB", "OvOB", "BvOB", "OvsO'"), 
                     labels=c("O vs.B","O vs.OB", "B vs.OB", "O vs. O' ")) +
  scale_color_manual(values = c('black', 'black', 'red', "black"), name = "Odors tested", 
                     breaks=c("OvB", "OvOB", "BvOB", "OvsO'"), 
                     labels=c("O vs.B","O vs.OB", "B vs.OB", "O vs. O' ")) +
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=18, angle = 45, hjust = 1, color=c("black", "red", "black")), 
        axis.text.y = element_text(face="bold",size=20), legend.position='none') +
  labs(x = "", y = "Performance Index (PI)",title="") +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1.5)
  #geom_signif(data=annotations,
   #           aes(xmin=start, xmax=end, annotations=label, 
    #              y_position=y, tip_length = tipLengths), 
     #         vjust = c(0.4,0.4,0.4,0.4,0.4,0.4), #SS
      #        textsize = c(10,10,10,10,10,10),
       #       manual=TRUE, size=0.5)

Plt_NF #Plot window : 900x740

## NP

DataNP = subset(DataFull, DataFull$Para == 'Negative Patterning')
DataNP$Genotype=factor((DataNP$Genotype), 
                       levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), 
                       ordered= TRUE)

annotations = data.frame(Para=c(
                                "Negative Patterning", "Negative Patterning"), 
                         start=c(
                                 "ShiXIIIxCS", "ShiXIIIxVT43924"),
                         end=c(
                               "ShiXIIIxVT43924", "CSxVT43924"),
                         y=c(
                             0.8, 0.9),
                         label=c(
                                 "*","*"),
                         tipLengths=c(
                                      0.08, 0.12))

Plt_NP = ggplot(DataNP) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("gray75","white","gray45")) +
  coord_cartesian(ylim=c(-0.3, 1.7)) +
  scale_y_continuous(breaks=seq(-0.4, 1.7,0.2), labels=scales::number_format(accuracy=0.1)) +
  scale_x_discrete(labels=c("ShiXIIIxCS" = "UAS only", "ShiXIIIxVT43924" = "UAS-Gal4",
                            "CSxVT43924" = "Gal4 only"))+
  theme_classic(base_size=26)+ # Base size changes every written element on the plot
  
  geom_point(aes(shape= OdTest, group=Genotype, color= OdTest),
             position=position_jitter(width=0.1), size=2, stroke=0.75) + # Stroke = point thickness
  scale_shape_manual(values = c(5, 16, 17, 9), name = "Odors tested", 
                     breaks=c("OvB", "OvOB", "BvOB", "OvsO'"), 
                     labels=c("O vs.B","O vs.OB", "B vs.OB", "O vs. O' ")) +
  scale_color_manual(values = c('black', 'black', 'black', "black"), name = "Odors tested", 
                     breaks=c("OvB", "OvOB", "BvOB", "OvsO'"), 
                     labels=c("O vs.B","O vs.OB", "B vs.OB", "O vs. O' ")) +
  theme(plot.title= element_text(hjust =0.5),
        axis.text.x= element_text(face="bold",size=18, angle = 45, hjust = 1,color=c("black", "red", "black")), 
        axis.text.y = element_text(face="bold",size=20), legend.position='none') +
  labs(x = "", y = "Performance Index (PI)",title="") +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1.5)
  #geom_signif(data=annotations,
           #   aes(xmin=start, xmax=end, annotations=label, 
            #      y_position=y, tip_length = tipLengths), 
            #  vjust = c( 0.4,0.4,0.4,0.4,0.4,0.4), #SS
            #  textsize = c(10,10,10,10,10,10),
            #  manual=TRUE, size=0.5)

Plt_NP

#PF

DataPF = subset(DataFull, DataFull$Para == 'Positive Featuring')
DataPF$Genotype=factor((DataPF$Genotype), 
                       levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), 
                       ordered= TRUE)
annotations = data.frame(Para=c(
                                "Positive Featuring"), 
                         start=c(
                                 "ShiXIIIxCS"),
                         end=c(
                               "ShiXIIIxVT43924"),
                         y=c(
                             1.6),
                         label=c(
                                 "**"),
                         tipLengths=c(
                                      0.03))

Plt_PF = ggplot(DataPF) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("gray75","white","gray45")) +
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
        axis.text.y = element_text(face="bold",size=14), legend.position='none') +
  labs(x = "Genotype", y = "Relative Performance Index (PI)",title="Positive Featuring") +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=2)+
  geom_signif(data=annotations,
              aes(xmin=start, xmax=end, annotations=label, 
                  y_position=y, tip_length = tipLengths), 
              vjust = c( 0.4,0,0), #SS
              textsize = c(10,10,10),
              manual=TRUE, size=0.5)

Plt_PF

### PP

DataPP = subset(DataFull, DataFull$Para == 'Positive Patterning')
DataPP$Genotype=factor((DataPP$Genotype), 
                       levels=c('ShiXIIIxCS', 'ShiXIIIxVT43924', 'CSxVT43924'), 
                       ordered= TRUE)

annotations = data.frame(Para=c(
                                "Positive Patterning"), 
                         start=c(
                                 "ShiXIIIxCS"),
                         end=c(
                               "CSxVT43924"),
                         y=c(
                             1.5),
                         label=c(
                                 "n.s"),
                         tipLengths=c(
                                      0))

Plt_PP = ggplot(DataPP) +
  aes(x = Genotype, y = IP) +
  geom_boxplot(outlier.shape=NA, lwd=1, fatten=0.75, 
               fill = c("gray75","white","gray45")) +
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
        axis.text.y = element_text(face="bold",size=14), legend.position='none') +
  labs(x = "Genotype", y = "Relative Performance Index (PI)",title="Positive Patterning") +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=2)+
  geom_signif(data=annotations,
              aes(xmin=start, xmax=end, annotations=label, 
                  y_position=y, tip_length = tipLengths), 
              vjust = c( -0.2,0,0), #SS
              textsize = c(6,6,6),
              manual=TRUE, size=0.5)
Plt_PP # vraie : 900x740

## Full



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


legend.position='none'


####  Behaviour vs Model (Model Part) ####

Data_Comp <- read_excel("~/Google Drive/Thèse/Models/Comp_APL.xlsx")

##DC 
Comp_DC = subset(Data_Comp, Data_Comp$Protocol=="DC")
Comp_DC = subset(Comp_DC, Comp_DC$NbCycles=="5 cycles")


ggplot(Comp_DC) +
  aes(x = Condition, y = IP, colour = Condition) +
  geom_boxplot() +
  coord_cartesian(ylim=c(-310, 310)) +
  scale_color_manual(values= c("black","red"))+
  labs(y = "Learning Index (LI)", title = "Simulated Differential Conditioning", x="")+
  theme_light(base_size= 24)+
  theme(plot.title= element_text(hjust =0.5, size = 30),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)
        , axis.title.y = element_text(size=20), legend.text=element_text(size=20), legend.position = 'none') +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1)

#NF
Comp_NF = subset(Data_Comp, Data_Comp$Protocol=="NF")
Comp_NF = subset(Comp_NF, Comp_NF$NbCycles=="5 cycles")


ggplot(Comp_NF) +
  aes(x = Condition, y = IP, colour = Condition) +
  geom_boxplot() +
  coord_cartesian(ylim=c(-310, 310)) +
  scale_color_manual(values= c("black","red"))+
  labs(y = "Learning Index (LI)", title = "Simulated Negative Featuring", x="")+
  theme_light(base_size= 24)+
  theme(plot.title= element_text(hjust =0.5, size = 30),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)
        , axis.title.y = element_text(size=20), legend.text=element_text(size=20), legend.position = 'none') +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1)

#NP
Comp_NP = subset(Data_Comp, Data_Comp$Protocol=="NP")
Comp_NP = subset(Comp_NP, Comp_NP$NbCycles=="5 cycles")


ggplot(Comp_NP) +
  aes(x = Condition, y = IP, colour = Condition) +
  geom_boxplot() +
  coord_cartesian(ylim=c(-310, 310)) +
  scale_color_manual(values= c("black","red"))+
  labs(y = "Learning Index (LI)", title = "Simulated Negative Patterning", x="")+
  theme_light(base_size= 24)+
  theme(plot.title= element_text(hjust =0.5, size = 30),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)
        , axis.title.y = element_text(size=20), legend.text=element_text(size=20), legend.position = 'none') +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1)

#PF
Comp_PF = subset(Data_Comp, Data_Comp$Protocol=="PF")
Comp_PF = subset(Comp_PF, Comp_PF$NbCycles=="5 cycles")


ggplot(Comp_PF) +
  aes(x = Condition, y = IP, colour = Condition) +
  geom_boxplot() +
  coord_cartesian(ylim=c(-310, 310)) +
  scale_color_manual(values= c("black","red"))+
  labs(y = "Learning Index (LI)", title = "Simulated Positive Featuring", x="")+
  theme_light(base_size= 24)+
  theme(plot.title= element_text(hjust =0.5, size = 30),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)
        , axis.title.y = element_text(size=20), legend.text=element_text(size=20), legend.position = 'none') +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1)

#PP
Comp_PP = subset(Data_Comp, Data_Comp$Protocol=="PP")
Comp_PP = subset(Comp_PP, Comp_PP$NbCycles=="5 cycles")


ggplot(Comp_PP) +
  aes(x = Condition, y = IP, colour = Condition) +
  geom_boxplot() +
  coord_cartesian(ylim=c(-310, 310)) +
  scale_color_manual(values= c("black","red"))+
  labs(y = "Learning Index (LI)", title = "Simulated Positive Patterning", x="")+
  theme_light(base_size= 24)+
  theme(plot.title= element_text(hjust =0.5, size = 30),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)
        , axis.title.y = element_text(size=20), legend.text=element_text(size=20), legend.position = 'none') +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1)



#### CS+ CS- Comp ####
Data_F3 <- read_excel("~/Google Drive/Thèse/Models/CSplusCS-Block.xlsx")

F3_Comp = subset(Data_F3, Data_F3$Protocol=="NP")
F3_Comp = subset(F3_Comp, F3_Comp$NbCycles=="5")

F3_Comp$Condition=factor((F3_Comp$Condition), 
                         levels=c('CS min','CS plus', 'Both'), 
                         ordered= TRUE)

ggplot(F3_Comp) +
  aes(x = Condition, y = IP, colour = Condition) +
  geom_boxplot() +
  coord_cartesian(ylim=c(-310, 310)) +
  scale_color_manual(values= c("black","red", "grey"))+
  labs(y = "Learning Index (LI)", title = "Simulated selective APL inhibition", x="APL inhibition phase")+
  theme_light(base_size= 24)+
  theme(plot.title= element_text(hjust =0.5, size = 30),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)
        , axis.title.y = element_text(size=20), legend.text=element_text(size=20), legend.position = 'none') +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1)


Data_inhib_KC$Cycle = as.integer(Data_inhib_KC$Cycle)

Para = unique(Data_inhib_KC$Protocol)

Intercepts = vector('numeric')
Slopes = vector('numeric')

for (p in 1 : length(Para)){
  
  ElData = subset(Data_inhib_KC, Data_inhib_KC$Protocol==Para[p])
  
  LModel = lm(data=ElData, IP~Cycle)
  
  Intercepts [p]= LModel$coefficients[1]
  Slopes[p]= LModel$coefficients[2]
  
}
