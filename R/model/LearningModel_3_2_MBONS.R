# Description : A working model on 1 fly learning.

rm(list=ls())

source("SimilarityCalc.R") # Call a function designed to compute odor similarity.
source("MB_Process_TwoMBON_New.R") # Call a function designed to compute odor signal whithin MB.
#source("MB_Process_TwoMBON_New_2.R") # Call a function designed to compute odor signal whithin MB.
#source("MB_process_Fused.R")
#source('CompoundGen_Legacy.r') # Call a function designed to produce 2 random odors and their compound.
source('CompoundGen.r')
source('OdorSimulator.r') # Call a function designed to produce 2 random odors with +/- similarity


#### Parameters setting ####

# Glomeruli settings
GL = 49
PNout = 3
Pa = 0.8
nGL=0.69

# PN settings

PN = GL*PNout

# MB settings

KC = 2000  # Number of KC in the MB (from Aso et al., 2014)
Connect = 0.043 # Sets KC/PN connectivity (In Drosophila, each KC receives the input from 2 to 11 PN, an average of 6.5 PN, heance 13 000 synases are used whithin the 300 000 possibilities)
PAPL_Test = 6 # Sets the strengh of APL inhibition Base = 6 during test.
PAPL_CSmin = 6 # Sets the strengh of APL inhibition when CS is presented without US
PAPL_CSplus = 5.5 # Sets the strengh of APL inhibition when CS is paired with US
SpikeT = 1.2     # Sets Spiking threshold in the MB. If overall excitation of KC is above SpikeT, it produces an action potential.

# PAPL = 6, SpikeT = 1.2 gives ~ 8.8 % KC activated which is close to Drosophila in vivo measures.

LR_CSplus= 1 # Sets the learning rate, which is the synaptic weigth change strength throughout Simu when CS is paired with US.
LR0=0
CR0=0 # working value for CR : 0.1. CR0 is the CS+ case where there is no conditioned inhibition.
CR_CSminus = 0.3 # Sets the conditioned inhibition rate of non reinforced KC Default 0.1
CR_CSplus = 0.1 #default : 0.32
LR_CSmin = 0
LR_CSmin0 = 0
CR_APL = 0.0
CR_APL0 = 0
APL_coef0=rep(1, length = KC)
APL_inhib = 0
APL_inhib0 = 0

MatPN_KC = matrix(rbinom((KC*PN), 1, Connect), nrow = KC, ncol = PN) # Creates a PN/KC connectivity matrix : apply 1 (= synapse) to a given amount (Connect) of potential PN/KC synapses, else 0.

KcCoef0 = rep(1, length = KC)

Cycles=5

#### Loop initialisation ####

Trials = 100

PropA = vector("numeric") # Vectors to store proportion of activated PN for each odor
PropB = vector("numeric")
PropAB = vector("numeric")
PropC_1 = vector("numeric")
PropC_2 = vector("numeric")

PN_Sim_Rel.A_AB = vector("numeric")
PN_Sim_Abs.A_AB = vector("numeric")
PN_Sim_Rel.A_B = vector("numeric")
PN_Sim_Abs.A_B = vector("numeric")
PN_Sim_Rel.B_AB = vector("numeric")
PN_Sim_Abs.B_AB = vector("numeric")
PN_Sim_Abs.C = vector("numeric")
PN_Sim_Rel.C = vector("numeric")

PropKC_A = vector("numeric") # Vectors to store proportion of activated KC for each odor
PropKC_B = vector("numeric") 
PropKC_AB = vector("numeric") 
PropKC_C = vector("numeric") 

KC_sim_Rel_AvB = vector("numeric") # Vectors to store relative and absolute similarity among A, B and AB.
KC_sim_Abs_AvB = vector("numeric") 

KC_sim_Rel_AvAB = vector("numeric") 
KC_sim_Abs_AvAB = vector("numeric") 

KC_sim_Rel_BvAB = vector("numeric") 
KC_sim_Abs_BvAB = vector("numeric") 

KC_sim_Rel_C = vector("numeric") 
KC_sim_Abs_C = vector("numeric") 

PerfDC = vector('numeric')
PerfNF = vector('numeric')
PerfNP = vector('numeric')
PerfPF = vector('numeric')
PerfPP = vector('numeric')
PerfSS = vector('numeric')

CSmin_choice_DC = vector('numeric')
CSmin_choice_SS = vector('numeric')
CSmin_choice_NF = vector('numeric')
CSmin_choice_NP = vector('numeric')
CSmin_choice_PF = vector('numeric')
CSmin_choice_PP = vector('numeric')

#### Simulation ####

for (t in 1 : Trials){
  #### PN vector generation #### 
  
  Odors = CompoundGen(GL, nGL) # Odors generation
  Odorsim = Odorsimulator(GL, nGL, Pa, PNout)
  
  #### Each odor is a pattern of activated glomeruli ####
  
  ODA = unlist(Odors[1])
  ODB = unlist(Odors[2]) #Odors are extracted from CompoundGen results
  ODAB = unlist(Odors[3])
  ODC_1 = Odorsim$Odor1GL
  ODC_2 = Odorsim$Odor2GL
  
  #### Each glomeruli projects via a given number of PN onto MB ####
  
  ODA_PN = rep(ODA, each = PNout) 
  ODB_PN = rep(ODB, each = PNout) #Vector of PN activation = each glomerulus*Number of output PN
  ODAB_PN = rep(ODAB, each = PNout)
  ODC_1_PN = rep(ODC_1, each = PNout)
  ODC_2_PN = rep(ODC_2, each = PNout)
  
  PropA = append(PropA, (sum(ODA_PN) / (GL*PNout)))
  PropB = append(PropB, (sum(ODB_PN) / (GL*PNout))) #Compute proportion of active PN for each odor (Control for ~ 0.69 total PN active)
  PropAB = append(PropAB, (sum(ODAB_PN) / (GL*PNout)))
  PropC_1 = append(PropC_1, (sum(ODC_1_PN) / (GL*PNout)))
  PropC_2 = append(PropC_2, (sum(ODC_2_PN) / (GL*PNout)))
  
  #### Similarity at PN level calculation ####
  
  PN_Sim.A_AB = SimilarityCalc(ODA_PN, ODAB_PN)
  PN_Sim_Abs.A_AB = append(PN_Sim_Abs.A_AB, PN_Sim.A_AB$Sim_abs) #Compute similarity between A & AB at PN lvl
  PN_Sim_Rel.A_AB = append(PN_Sim_Rel.A_AB, PN_Sim.A_AB$Sim_rel)
  
  PN_Sim.A_B = SimilarityCalc(ODA_PN, ODB_PN)
  PN_Sim_Abs.A_B = append(PN_Sim_Abs.A_B, PN_Sim.A_B$Sim_abs) #Compute similarity between A & B at PN lvl
  PN_Sim_Rel.A_B = append(PN_Sim_Rel.A_B, PN_Sim.A_B$Sim_rel)
  
  PN_Sim.B_AB = SimilarityCalc(ODB_PN, ODAB_PN)
  PN_Sim_Abs.B_AB = append(PN_Sim_Abs.B_AB, PN_Sim.B_AB$Sim_abs) #Compute similarity between B & AB at PN lvl
  PN_Sim_Rel.B_AB = append(PN_Sim_Rel.B_AB, PN_Sim.B_AB$Sim_rel)
  
  PN_Sim.C = SimilarityCalc(ODC_1_PN, ODC_2_PN)
  PN_Sim_Abs.C = append(PN_Sim_Abs.C, PN_Sim.C$Sim_abs) #Compute similarity between B & AB at PN lvl
  PN_Sim_Rel.C = append(PN_Sim_Rel.C, PN_Sim.C$Sim_rel)
  
  #### MB processing ####
  
  #### Conditioning ####
  
  MBON_App = rep(1, length=KC)    # Creates a vector to store all epsp (excitatory post synaptic potentials) coming from the KC. Initially 1 everywhere.
  MBON_App_DC = rep(1, length=KC)    
  MBON_App_NF = rep(1, length=KC)
  MBON_App_NP = rep(1, length=KC)
  MBON_App_PF = rep(1, length=KC)
  MBON_App_PP = rep(1, length=KC)
  MBON_App_SS = rep(1, length=KC)
  MBON_App_RL = rep(1, length=KC)
  
  MBON_Av = rep(1, length=KC)    # Creates a vector to store all epsp (excitatory post synaptic potentials) coming from the KC. Initially 1 everywhere.
  MBON_Av_DC = rep(1, length=KC)    
  MBON_Av_NF = rep(1, length=KC)
  MBON_Av_NP = rep(1, length=KC)
  MBON_Av_PF = rep(1, length=KC)
  MBON_Av_PP = rep(1, length=KC)
  MBON_Av_SS = rep(1, length=KC)
  MBON_Av_RL = rep(1, length=KC)
  
  KcCoef_DC = rep(1, length=KC)
  KcCoef_NF = rep(1, length=KC)
  KcCoef_NP = rep(1, length=KC)
  KcCoef_PF = rep(1, length=KC)
  KcCoef_PP = rep(1, length=KC)
  KcCoef_SS = rep(1, length=KC)
  KcCoef_RL = rep(1, length=KC)
  
  APL_DC = rep(1, length=KC)
  APL_NF = rep(1, length=KC)
  APL_NP = rep(1, length=KC)
  APL_PF = rep(1, length=KC)
  APL_PP = rep(1, length=KC)
  APL_SS = rep(1, length=KC)
  APL_RL = rep(1, length=KC)
  
  PAPL_CSplus_DC = PAPL_CSplus
  PAPL_CSplus_NF = PAPL_CSplus
  PAPL_CSplus_NP = PAPL_CSplus
  PAPL_CSplus_PF = PAPL_CSplus
  PAPL_CSplus_PP = PAPL_CSplus
  PAPL_CSplus_SS = PAPL_CSplus
  PAPL_CSplus_RL = PAPL_CSplus
  
  for (c in 1 : Cycles){
    #### Differential conditionning ####
    
    DCA = MB_Process(ODA_PN, KC, PN, SpikeT, PAPL_CSplus_DC, MatPN_KC, MBON_App_DC, LR_CSplus, CR_CSminus, US=TRUE, KcCoef_DC, MBON_Av_DC, LR_CSmin, CR_CSplus, APL_DC, CR_APL, APL_inhib) # Learn ODA / US association
    DCB = MB_Process(ODB_PN, KC, PN, SpikeT, PAPL_CSmin, MatPN_KC, DCA$MBON_R , LR_CSplus, CR_CSminus, US=FALSE, DCA$KcCoef, DCA$MBON_NR, LR_CSmin, CR_CSplus, DCA$APL_coef, CR_APL, APL_inhib) # Learn ODB / no US
    
    MBON_App_DC = DCB$MBON_R # Keep the "trained" MBON for next cycle
    MBON_Av_DC = DCB$MBON_NR
    #KcCoef_DC = ifelse(DCA$rKC>0,1, DCB$KcCoef) # Test of specific inhibition of KC responses to CS- only
    KcCoef_DC=DCB$KcCoef
    #KcCoef_DC[DCA$rKC>0] = 1
    APL_DC = DCB$APL_coef 
    PAPL_CSplus_DC = DCA$PAPL
    
    #### Negative Featuring ####
    
    NFA = MB_Process(ODA_PN, KC, PN, SpikeT, PAPL_CSplus_NF, MatPN_KC, MBON_App_NF, LR_CSplus, CR_CSminus, US=TRUE, KcCoef_NF,MBON_Av_NF, LR_CSmin, CR_CSplus, APL_NF, CR_APL, APL_inhib) # Learn ODA / US association
    NFAB = MB_Process(ODAB_PN, KC, PN, SpikeT, PAPL_CSmin, MatPN_KC, NFA$MBON_R, LR_CSplus, CR_CSminus, US=FALSE, NFA$KcCoef,NFA$MBON_NR, LR_CSmin, CR_CSplus, NFA$APL_coef, CR_APL, APL_inhib) # Learn ODAB / no US
    
    MBON_App_NF = NFAB$MBON_R # Keep the "trained" MBON for next cycle
    MBON_Av_NF = NFAB$MBON_NR
    #KcCoef_NF = ifelse(NFA$rKC>0, 1, NFAB$KcCoef)
    KcCoef_NF = NFAB$KcCoef
    #KcCoef_NF[NFA$rKC>0] = 1
    APL_NF = NFAB$APL_coef
    PAPL_CSplus_NF = NFA$PAPL
    
    #### Negative Patterning ####
    
    NPA = MB_Process(ODA_PN, KC, PN, SpikeT, PAPL_CSplus_NP, MatPN_KC, MBON_App_NP, LR_CSplus, CR_CSminus, US=TRUE, KcCoef_NP, MBON_Av_NP, LR_CSmin, CR_CSplus, APL_NP, CR_APL, APL_inhib) # Learn ODA / US association
    PAPL_CSplus_NP = NPA$PAPL
    NPB = MB_Process(ODB_PN, KC, PN, SpikeT, PAPL_CSplus_NP, MatPN_KC, NPA$MBON_R, LR_CSplus, CR_CSminus, US=TRUE, NPA$KcCoef, NPA$MBON_NR, LR_CSmin, CR_CSplus, NPA$APL_coef, CR_APL, APL_inhib) # Learn ODB / US association
    NPAB = MB_Process(ODAB_PN, KC, PN, SpikeT, PAPL_CSmin, MatPN_KC, NPB$MBON_R, LR_CSplus, CR_CSminus, US=FALSE, NPB$KcCoef, NPB$MBON_NR, LR_CSmin, CR_CSplus, NPB$APL_coef, CR_APL, APL_inhib) # Learn ODAB / no US
    
    MBON_App_NP = NPAB$MBON_R # Keep the "trained" MBON for next cycle
    MBON_Av_NP = NPAB$MBON_NR
    #KcCoef_NP = ifelse(NPA$rKC>0 | NPB$rKC>0, 1, NPAB$KcCoef)
    KcCoef_NP = NPAB$KcCoef
    #KcCoef_NP[NPA$rKC>0 | NPB$rKC>0] = 1
    APL_NP = NPAB$APL_coef
    PAPL_CSplus_NP = NPB$PAPL
    
    #### Positive Featuring ####
    
    PFAB = MB_Process(ODAB_PN, KC, PN, SpikeT, PAPL_CSplus_PF, MatPN_KC, MBON_App_PF, LR_CSplus, CR_CSminus, US=TRUE, KcCoef_PF, MBON_Av_PF, LR_CSmin, CR_CSplus, APL_PF, CR_APL, APL_inhib) # Learn ODAB / US association
    PFA = MB_Process(ODA_PN, KC, PN, SpikeT, PAPL_CSmin, MatPN_KC, PFAB$MBON_R, LR_CSplus, CR_CSminus, US=FALSE, PFAB$KcCoef, PFAB$MBON_NR, LR_CSmin, CR_CSplus, PFAB$APL_coef, CR_APL, APL_inhib) # Learn ODA / no US
    
    MBON_App_PF = PFA$MBON_R # Keep the "trained" MBON for next cycle
    MBON_Av_PF = PFA$MBON_NR
    #KcCoef_PF = ifelse(PFAB$rKC >0, 1, PFA$KcCoef)
    KcCoef_PF = PFA$KcCoef
    #KcCoef_PF[PFAB$rKC>0] = 1
    APL_PF = PFA$APL_coef
    PAPL_CSplus_PF = PFAB$PAPL
    
    #### Positive Patterning ####
    
    PPAB = MB_Process(ODAB_PN, KC, PN, SpikeT, PAPL_CSplus_PP, MatPN_KC, MBON_App_PP, LR_CSplus, CR_CSminus, US=TRUE, KcCoef_PP, MBON_Av_PP, LR_CSmin, CR_CSplus, APL_PP, CR_APL, APL_inhib) # Learn ODAB / US association
    PPA = MB_Process(ODA_PN, KC, PN, SpikeT, PAPL_CSmin, MatPN_KC, PPAB$MBON_R, LR_CSplus, CR_CSminus, US=FALSE, PPAB$KcCoef, PPAB$MBON_NR, LR_CSmin, CR_CSplus, PPAB$APL_coef, CR_APL, APL_inhib) # Learn ODA / no US
    KcCoef_PP = PPA$KcCoef
    PPB = MB_Process(ODB_PN, KC, PN, SpikeT, PAPL_CSmin, MatPN_KC, PPA$MBON_R, LR_CSplus, CR_CSminus, US=FALSE, PPA$KcCoef,PPA$MBON_NR, LR_CSmin, CR_CSplus, PPA$APL_coef, CR_APL, APL_inhib) # Learn ODB / no US
    
    MBON_App_PP = PPB$MBON_R # Keep the "trained" MBON for next cycle
    MBON_Av_PP = PPB$MBON_NR
    #KcCoef_PP = ifelse(PPAB$rKC>0, 1, PPB$KcCoef)
    KcCoef_PP = PPB$KcCoef
    #KcCoef_PP[PPAB$rKC>0] = 1
    APL_PP = PPB$APL_coef
    PAPL_CSplus_PP=PPAB$PAPL
    
    #### DC with similar stimuli ####
    
    SSC_1 = MB_Process(ODC_1_PN, KC, PN, SpikeT, PAPL_CSplus_SS, MatPN_KC, MBON_App_SS, LR_CSplus, CR_CSminus, US=TRUE, KcCoef_SS, MBON_Av_SS, LR_CSmin, CR_CSplus, APL_SS, CR_APL, APL_inhib) # Learn C/US association
    SSC_2 = MB_Process(ODC_2_PN, KC, PN, SpikeT, PAPL_CSmin, MatPN_KC, SSC_1$MBON_R, LR_CSplus, CR_CSminus, US=FALSE, SSC_1$KcCoef, SSC_1$MBON_NR, LR_CSmin, CR_CSplus, SSC_1$APL_CS, CR_APL, APL_inhib) # Learn C' / no US
    
    MBON_App_SS = SSC_2$MBON_R # Keep the "trained" MBON for next cycle
    MBON_Av_SS = SSC_2$MBON_NR
    #KcCoef_SS=ifelse(SSC_1$rKC>0, 1, SSC_2$KcCoef)
    KcCoef_SS=SSC_2$KcCoef
    #KcCoef_SS[SSC_1$rKC>0] = 1
    APL_SS = SSC_2$APL_coef
    PAPL_CSplus_SS=SSC_1$PAPL
    
    #### Similarity at KC level ####
    
    KC_Sim_AvB=SimilarityCalc(DCA$rKC,DCB$rKC) # Get the similarity at the KC level for A v B
    KC_sim_Rel_AvB=append(KC_sim_Rel_AvB,KC_Sim_AvB$Sim_rel)
    KC_sim_Abs_AvB=append(KC_sim_Abs_AvB,KC_Sim_AvB$Sim_abs)
    
    KC_Sim_AvAB = SimilarityCalc(DCA$rKC, NFAB$rKC) # Similarity at the KC level for A v AB
    KC_sim_Rel_AvAB=append(KC_sim_Rel_AvAB,KC_Sim_AvAB$Sim_rel)
    KC_sim_Abs_AvAB=append(KC_sim_Abs_AvAB,KC_Sim_AvAB$Sim_abs)
    
    KC_Sim_BvAB = SimilarityCalc(DCB$rKC, NFAB$rKC) # Similarity at the KC level for B v AB
    KC_sim_Rel_BvAB=append(KC_sim_Rel_BvAB,KC_Sim_BvAB$Sim_rel)
    KC_sim_Abs_BvAB=append(KC_sim_Abs_BvAB,KC_Sim_BvAB$Sim_abs)
    
    KC_Sim_C = SimilarityCalc(SSC_1$rKC, SSC_2$rKC) # Similarity at the KC level for C v C'
    KC_sim_Rel_C=append(KC_sim_Rel_C,KC_Sim_C$Sim_rel)
    KC_sim_Abs_C=append(KC_sim_Abs_C,KC_Sim_C$Sim_abs)
    
    #### Test ####
    
    DCA_Test = MB_Process(ODA_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_DC, LR0, CR0, US=FALSE, KcCoef_DC,MBON_Av_DC, LR0, CR0, APL_DC, CR0, APL_inhib0)
    DCB_Test = MB_Process(ODB_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_DC, LR0, CR0, US=FALSE, KcCoef_DC,MBON_Av_DC, LR0, CR0, APL_DC, CR0, APL_inhib0)
    Choice_DC_A = sum(MBON_App_DC*DCA_Test$rKC - MBON_Av_DC*DCA_Test$rKC)
    Choice_DC_B = sum(MBON_App_DC*DCB_Test$rKC - MBON_Av_DC*DCB_Test$rKC)
    
    CSmin_choice_DC = append(CSmin_choice_DC, Choice_DC_B)
    
    PerfDC = append(PerfDC, 
                    (Choice_DC_B - Choice_DC_A)) # DC perf = MBON activation for B vs A (note : all values are *-1 to better reflect choice)
    
    NFA_Test = MB_Process(ODA_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_NF, LR0, CR0, US=FALSE, KcCoef_NF,MBON_Av_NF, LR0, CR0, APL_NF, CR0, APL_inhib0)
    NFAB_Test = MB_Process(ODAB_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_NF, LR0, CR0, US=FALSE, KcCoef_NF,MBON_Av_NF, LR0, CR0, APL_NF, CR0, APL_inhib0)
    Choice_NF_A = sum(MBON_App_NF*NFA_Test$rKC - MBON_Av_NF*NFA_Test$rKC)
    Choice_NF_AB = sum(MBON_App_NF*NFAB_Test$rKC - MBON_Av_NF*NFAB_Test$rKC)
    
    CSmin_choice_NF = append(CSmin_choice_NF, Choice_NF_AB)
    
    PerfNF = append(PerfNF, 
                    (Choice_NF_AB-Choice_NF_A)) # NF perf = MBON activation for AB vs A
    
    NPA_Test = MB_Process(ODA_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_NP, LR0, CR0, US=FALSE, KcCoef_NP, MBON_Av_NP, LR0, CR0, APL_NP, CR0, APL_inhib0) # Learn ODA / US association
    NPB_Test = MB_Process(ODB_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_NP, LR0, CR0, US=FALSE, KcCoef_NP, MBON_Av_NP, LR0, CR0, APL_NP, CR0, APL_inhib0) # Learn ODA / US association
    NPAB_Test = MB_Process(ODAB_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_NP, LR0, CR0, US=FALSE, KcCoef_NP, MBON_Av_NP, LR0, CR0, APL_NP, CR0, APL_inhib0) # Learn ODA / US association
    Choice_NP_A = sum(MBON_App_NP*NPA_Test$rKC - MBON_Av_NP*NPA_Test$rKC)
    Choice_NP_AB = sum(MBON_App_NP*NPAB_Test$rKC - MBON_Av_NP*NPAB_Test$rKC)
    Choice_NP_B = sum(MBON_App_NP*NPB_Test$rKC - MBON_Av_NP*NPB_Test$rKC)
    
    CSmin_choice_NP = append(CSmin_choice_NP, Choice_NP_AB)
    
    NegPat = ((Choice_NP_AB-Choice_NP_A) 
              +(Choice_NP_AB-Choice_NP_B))/2 # NP perf = average of AB vs A and AB vs B
    PerfNP = append(PerfNP, NegPat)
    
    PFAB_Test = MB_Process(ODAB_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_PF, LR0, CR0, US=FALSE, KcCoef_PF, MBON_Av_PF, LR0, CR0, APL_PF, CR0, APL_inhib0) # Learn ODAB / US association
    PFA_Test = MB_Process(ODA_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_PF, LR0, CR0, US=FALSE, KcCoef_PF, MBON_Av_PF, LR0, CR0, APL_PF, CR0, APL_inhib0) # Learn ODAB / US association
    Choice_PF_A = sum(MBON_App_PF*PFA_Test$rKC - MBON_Av_PF*PFA_Test$rKC)
    Choice_PF_AB = sum(MBON_App_PF*PFAB_Test$rKC - MBON_Av_PF*PFAB_Test$rKC)
    
    CSmin_choice_PF = append(CSmin_choice_PF, Choice_PF_A)
    
    PerfPF = append(PerfPF, 
                    (Choice_PF_A-Choice_PF_AB)) # PF perf = A vs AB
    
    PPAB_Test = MB_Process(ODAB_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_PP, LR0, CR0, US=FALSE, KcCoef_PP, MBON_Av_PP, LR0, CR0, APL_PP, CR0, APL_inhib0) # Learn ODAB / US association
    PPA_Test = MB_Process(ODA_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_PP, LR0, CR0, US=FALSE, KcCoef_PP, MBON_Av_PP, LR0, CR0, APL_PP, CR0, APL_inhib0) # Learn ODAB / US association
    PPB_Test = MB_Process(ODB_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_PP, LR0, CR0, US=FALSE, KcCoef_PP, MBON_Av_PP, LR0, CR0, APL_PP, CR0, APL_inhib0) # Learn ODAB / US association
    Choice_PP_A = sum(MBON_App_PP*PPA_Test$rKC - MBON_Av_PP*PPA_Test$rKC)
    Choice_PP_AB = sum(MBON_App_PP*PPAB_Test$rKC - MBON_Av_PP*PPAB_Test$rKC)
    Choice_PP_B = sum(MBON_App_PP*PPB_Test$rKC - MBON_Av_PP*PPB_Test$rKC)
    
    CSmin_choice_PP = append(CSmin_choice_PP, ((Choice_PP_A+Choice_PP_B)/2))
    
    PosPat = ((Choice_PP_A-Choice_PP_AB) 
              +(Choice_PP_B-Choice_PP_AB))/2 # PP perf = average of A vs AB and B vs AB
    PerfPP = append(PerfPP, (PosPat)) 
    
    SSC_1_Test = MB_Process(ODC_1_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_SS, LR0, CR0, US=FALSE, KcCoef_SS, MBON_Av_SS, LR0, CR0, APL_SS, CR0, APL_inhib0) # Learn C/US association
    SSC_2_Test = MB_Process(ODC_2_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App_SS, LR0, CR0, US=FALSE, KcCoef_SS, MBON_Av_SS, LR0, CR0, APL_SS, CR0, APL_inhib0) # Learn C/US association
    Choice_SS_C_1 = sum(MBON_App_SS*SSC_1_Test$rKC - MBON_Av_SS*SSC_1_Test$rKC)
    Choice_SS_C_2 = sum(MBON_App_SS*SSC_2_Test$rKC - MBON_Av_SS*SSC_2_Test$rKC)
    
    CSmin_choice_SS = append(CSmin_choice_SS, Choice_SS_C_2)
    
    PerfSS = append(PerfSS, 
                    (Choice_SS_C_2-Choice_SS_C_1))
  }
  PropKC_A = append (PropKC_A, sum(MB_Process(ODA_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App, LR0, CR0, US=FALSE, KcCoef0, MBON_Av, LR0, CR0, APL_coef0, CR0, APL_inhib0)$rKC) / KC) 
  PropKC_B = append (PropKC_B, sum(MB_Process(ODB_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App, LR0, CR0, US=FALSE, KcCoef0, MBON_Av,LR0, CR0, APL_coef0, CR0, APL_inhib0)$rKC) / KC)  # Compute the proportion of active KC
  PropKC_AB = append (PropKC_AB, sum(MB_Process(ODAB_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App, LR0, CR0, US=FALSE, KcCoef0, MBON_Av, LR0, CR0, APL_coef0, CR0, APL_inhib0)$rKC) /KC)
  PropKC_C = append (PropKC_C, sum(MB_Process(ODC_1_PN, KC, PN, SpikeT, PAPL_Test, MatPN_KC, MBON_App, LR0, CR0, US=FALSE, KcCoef0, MBON_Av,LR0, CR0, APL_coef0, CR0, APL_inhib0)$rKC) /KC)
  
}

#print(mean(PropA))
#print(mean(PropB))
#print(mean(PropAB))
#print(mean(PropC_1))

print(mean(PropKC_A))
print(mean(PropKC_B))
print(mean(PropKC_AB))
print(mean(PropKC_C))

DataSim = data.frame('Trial'=rep(1:Trials, each = Cycles),'NbCycles' = rep(1:Cycles, length = Trials*Cycles), 'Protocol'=rep(c("DC","SS", "NF","NP","PF","PP"),each=Trials*Cycles), "IP"=c(PerfDC,PerfSS,PerfNF,PerfNP,PerfPF,PerfPP),
                     'CS_min_avoidance' =c(CSmin_choice_DC,CSmin_choice_SS, CSmin_choice_NF,CSmin_choice_NP,CSmin_choice_PF,CSmin_choice_PP) )
DataSim$NormIP = DataSim$IP/max(DataSim$IP)

#boxplot(PerfDC, PerfSS, PerfNF, PerfNP, PerfPF, PerfPP, names = c("DC", "SS","NF","NP","PF","PP"))

DataSim$Protocol = factor((DataSim$Protocol), levels=c("DC", "SS","NF","NP","PF","PP"), ordered= TRUE)
DataSim$NbCycles = factor((DataSim$NbCycles), levels=c("1","2","3","4","5"), ordered = TRUE)

AvPropKC = mean(c(PropKC_A, PropKC_B, PropKC_C, PropKC_AB))
SdPropKC = sd(c(PropKC_A, PropKC_B, PropKC_C, PropKC_AB))
#print(AvPropKC)
#print(SdPropKC)

DataSim = subset(DataSim, DataSim$Protocol != "SS")

mean(PropKC_A)
mean(PropKC_B)
mean(PropKC_AB)
boxplot(PropKC_A, PropKC_B, PropKC_AB)

library(ggplot2)
#quartz()
#x11()

#ggplot(DataSim) +
#  aes(x = Protocol, y = IP, color=NbCycles) +
#  geom_boxplot() +
#  labs(y = "Learning Index (LI)", title =paste("Inhibition of the KC : CRcsmin, plus = ", CR_CSminus,CR_CSplus, "Opposite MBON learning =", LR_CSmin, 
#                                           "\n", "APL during CS+=", PAPL_CSplus, "APL during CS-=", PAPL_CSmin))+
#  theme_light(base_size = 24)+
#  theme(plot.title= element_text(hjust =0.5, size = 14),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)
#        , axis.title.y = element_text(size=20)) +
#  #coord_cartesian(ylim=c(-150, 150)) +
#  geom_hline(yintercept=0, color="red", linetype=3, lwd=1)

DataSim = subset(DataSim, DataSim$Protocol != "PF")
DataSim = subset(DataSim, DataSim$Protocol != "PP")
#DataSim = subset(DataSim, DataSim$Protocol != "NF")
#DataSim = subset(DataSim, DataSim$Protocol != "NP")
#DataSim = subset(DataSim, DataSim$Protocol != "DC")

ggplot(DataSim) +
  aes(x = Protocol, y = IP, color=NbCycles) +
  geom_boxplot() +
  labs(y = "Learning Index (LI)", title =paste(""))+
  theme_light(base_size = 24)+
  theme(plot.title= element_text(hjust =0.5, size = 14),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)
        , axis.title.y = element_text(size=20)) +
  coord_cartesian(ylim=c(-100, 200)) +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1)


ggplot(DataSim) +
  aes(x = Protocol, y = CS_min_avoidance, color=NbCycles) +
  geom_boxplot() +
  labs(y = "Learning Index (LI)", title = "CS- elicited avoidance")+
  theme_light(base_size = 30)+
  theme(plot.title= element_text(hjust =0.5, size = 24),axis.text.x= element_text(face="bold",size=14, angle = 45, hjust = 1), axis.text.y = element_text(face="bold",size=20)
        , axis.title.y = element_text(size=20)) +
  geom_hline(yintercept=0, color="red", linetype=3, lwd=1)


boxplot(KC_sim_Rel_AvB, KC_sim_Rel_AvAB, KC_sim_Rel_BvAB)
boxplot(KC_sim_Abs_AvB, KC_sim_Abs_AvAB, KC_sim_Abs_BvAB)
boxplot(PN_Sim_Abs.A_B, PN_Sim_Abs.A_AB, PN_Sim_Abs.B_AB)


#### Data Analysis ####

hist(PropKC_A)
hist(PropA)
hist(PropB)
hist(PropAB)

DataSim$NbCycles = as.integer(DataSim$NbCycles)

Para = unique(DataSim$Protocol)

Intercepts = vector('numeric')
Slopes = vector('numeric')


for (p in 1 : length(Para)){
  
  ElData = subset(DataSim, DataSim$Protocol==Para[p])
  
  LModel = lm(data=ElData, IP~NbCycles)
  
  Intercepts [p]= LModel$coefficients[1]
  Slopes[p]= LModel$coefficients[2]
  
}

print(Intercepts)
print(Slopes)

write_xlsx(Data_blocked_APL,"/Users/ulric/Google Drive/Thèse/Models/Data_blocked_APL.xlsx")
Data_inhib_KC = DataSim
write_xlsx(Data_inhib_KC,"/Users/ulric/Google Drive/Thèse/Models/Data_inhib_KC.xlsx")
Data_CS_Block = DataSim
write_xlsx(Data_CS_Block,"/Users/ulric/Google Drive/Thèse/Models/Data_CS_Blocl.xlsx")
Data_CSplus_Block = DataSim
write_xlsx(Data_CSplus_Block,"/Users/ulric/Google Drive/Thèse/Models/Data_CSplus_Blocl.xlsx")
