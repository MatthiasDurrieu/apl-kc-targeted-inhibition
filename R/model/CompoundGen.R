CompoundGen <- function(GL=49, nGL=0.69, spikeT=0.40) {
  
  OD1_GL=rbinom(GL, 1, nGL) # produit un vecteur des GL qui vont être activés par l'odeur 1 au dessus du seuil de spike
  OD2_GL=rbinom(GL, 1, nGL)
  
  #Seuil de spike : 0.5 pour commencer
  
  for (i in 1:GL){
    if (OD1_GL[i] == 1){
      OD1_GL[i] = runif (1, min=spikeT, max = 1)
    } else {
      OD1_GL[i] = runif (1, min=0, max = spikeT)
    }
  }
  OD1_GLNorm = OD1_GL / sum(OD1_GL)
  
  for (i in 1:GL){
    if (OD2_GL[i] == 1){
      OD2_GL[i] = runif (1, min=spikeT, max = 1)
    } else {
      OD2_GL[i] = runif (1, min=0, max = spikeT)
    }
  }
  OD2_GLNorm = OD2_GL / sum(OD2_GL)
  
  Combo = OD1_GL + OD2_GL
  
  ComboNorm = Combo / sum(Combo)
  
  spikeT_Norm = 1.5*(spikeT / mean(c(sum(OD2_GL), sum(OD1_GL), sum(Combo)))) # Added a 35% factor to avoid too many GL activated.
  
  OD1_GLNorm_output = ifelse(OD1_GLNorm > spikeT_Norm, 1.0, 0.0)
  OD2_GLNorm_output = ifelse(OD2_GLNorm > spikeT_Norm, 1.0, 0.0)
  ComboNorm_output = ifelse(ComboNorm > spikeT_Norm, 1.0, 0.0)
  
  Result = list('OdorA'= OD1_GLNorm_output, 'OdorB'= OD2_GLNorm_output, 'OdorAB'= ComboNorm_output)
  
  return(Result)
}