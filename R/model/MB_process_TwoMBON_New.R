MB_Process <- function(OD, KC=2000, PN=150, SpikeT=1.2, PAPL=6, MatPN_KC, MBON_R, LR_CSplus=1.0, CR_CSminus=0.1, US = TRUE, KcCoef, MBON_NR, LR_CSmin=0, CR_CSplus=0, APL_coef, CR_APL, APL_inhib=0.1){
  
  # Traitement du signal olfactif dans les MB  
  rKC= as.numeric(MatPN_KC %*% OD) # Produit un vecteur d'espn au niveau des KC en réalisant le produit scalaire (somme des produits)
  # De la matrice de connectivité par le vecteur de pattern d'excitation des PN par l'odeur 1.
  # Si le PN d'intérêt est excité par l'odeur et qu'il forme une synapse avec la KC d'intérêt alors il lui transmet l'espn.
  
  # Feedback par les APL  
  
  rKC=rKC/(PAPL*APL_coef) # Divise la valeur d'excitation de chaque KC par la puissance d'APL.
  
  # Spiking des KC suffisamment actives  
  
  rKC[rKC < SpikeT] = 0.0  # Sinon, valeur 0
  rKC[rKC >= SpikeT] = 1.0  # Si l'epsp post-APL est au dessus du seuil de potentiel d'action, la KC émet un potentiel d'action, donc valeur 1
  
  # Transmission au MBON  
  
  #MBON = MBON*rKC # Base : synapses potentially reinforced are only those where a KC spiked.
  
  if (US == TRUE){
    MBON_R = MBON_R - rKC * LR_CSplus * (0 + MBON_R)
    KcCoef[rKC > 0.0] = KcCoef[rKC > 0.0] + (KcCoef[rKC > 0.0]*CR_CSplus*(1.5-KcCoef[rKC > 0.0]))
    #KcCoef[KcCoef >= 1.0] = 1.0
    #APL_coef[rKC > 0.0] = APL_coef[rKC > 0.0] - (APL_coef[rKC > 0.0]*CR_APL)
    PAPLi = PAPL-APL_inhib
    
  } else {
    KcCoef[rKC > 0.0] = KcCoef[rKC > 0.0] - (KcCoef[rKC > 0.0]*CR_CSminus*(0+KcCoef[rKC > 0.0]))
    KcCoef[rKC <= 0.0] = KcCoef[rKC <= 0.0]
    APL_coef[rKC > 0.0] = APL_coef[rKC > 0.0] + (APL_coef[rKC > 0.0]*CR_APL)
    #APL_coef[APL_coef>=1] = 1
    MBON_NR = MBON_NR - rKC * LR_CSmin * (0 + MBON_NR) 
    PAPLi = PAPL
    
    
  } 
  
  rKC = rKC * KcCoef
  #MBON = ifelse (US, MBON + (rKC*LR), MBON) # If odor is reinforced, each KC/MBON synapse is reinforced by a LR factor. Else, MBON remains the same.
  
  Result = list( "rKC" = rKC, "MBON_R" = MBON_R,  "MBON_NR" = MBON_NR, "KcCoef" = KcCoef, "APL_coef" = APL_coef, "PAPL" = PAPLi)
  return(Result)
}


