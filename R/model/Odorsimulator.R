Odorsimulator <- function(GL=49, nGL=0.69, Pa=0.69, PN=3){ # GL= number of Glomeruli ; nGL = proportion of total activated glomeruli ; Pa = Probability for a given glomerulus to be activated by OD2 if it was activated by OD1 ; PN : Number of PN projecting from GL to MB.

  OD1_GL=rbinom(GL, 1, nGL) # Produit le vecteur des GL activés par l'odeur 1
  GLa= sum(OD1_GL)*Pa       # Nombre de GL effectivement activés par l'odeur 1 (en moyenne GLt), multiplié par la probabilité 
  # qu'un GL soit activé par l'odeur 2 s'il a été activé par l'odeur 1.
  # Donne le nombre moyen de GL activés par l'odeur 2 alors qu'ils ont été activés par l'odeur 1
  GL_od2 = rbinom(GL, 1, nGL) # Produit un vecteur avec le nombre de GL total effectivement activés par l'odeur 2
  Reste=sum(GL_od2)-GLa    # Calcule le nombre attendu de GL activés par l'odeur 2 qui ne sont pas activés par l'odeur 1
  Pcomp=Reste/length(OD1_GL[OD1_GL==0]) # Calcule la probabilité par GL non activés par l'odeur 1 qu'il soit activé par l'odeur 2.
  
  OD2_GL=rep(0, length=GL) # Initialise l'odeur 2
  
  for (i in 1:GL){ # Pour chaque GL de l'odeur 2
    if (OD1_GL[i]==1){ # S'il est déjà activé par l'odeur 1
      if (runif(1)<Pa){ # Il a une probabilité Pa d'activer aussi l'odeur 2
        OD2_GL[i]=1
      } else {
        OD2_GL[i]=0
      }
    } else {
      if (runif(1)<Pcomp){
        OD2_GL[i]=1
      } else {
        OD2_GL[i]=0
      }
    }
  }
 OD1_PN = rep(OD1_GL, each=PN)
 OD2_PN = rep(OD2_GL, each=PN)
 Result=list("Odor1GL"=OD1_GL,"Odor2GL"=OD2_GL,"Odor1"=OD1_PN,"Odor2"=OD2_PN, "Pa"=Pa)
 return(Result)
}
