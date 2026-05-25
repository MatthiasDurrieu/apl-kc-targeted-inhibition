SimilarityCalc <- function(Vec1, Vec2){
  cAct = sum(pmin(Vec1 , Vec2))      # Get the amount of cells activated both by stimulus 1 and 2
  dAct = sum(abs(Vec1-Vec2))  # Get the amount of cells activated only by stimulus 1 or 2
  mAct = ((sum(Vec1)+sum(Vec2))/2)       # Get the average amount of cells activated by a given odor
  
  Sim_abs = cAct/(dAct+cAct) # Get the absolute similarity between the 2 stimuli, aka the ratio between the amount of cells activated in common and the total number of cells activated.
  
  Sim_rel = cAct/mAct # Get the relative similarity between the 2 stimuli, aka the ratio between the amount of cells activated in common and the average amount of cells activated by one odor.
  
  Result = list('Sim_rel'=Sim_rel, 'Sim_abs'=Sim_abs)
  
  return(Result)
}