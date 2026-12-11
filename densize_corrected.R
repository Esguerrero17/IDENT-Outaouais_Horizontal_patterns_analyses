#init.dens <- pred_abund
#final.dens <- abundances_tr
#final.yield <- prod_sp_y

#BioDivExpt.1$InitDens


densize_c <- function(init.dens, final.dens, final.yield, germ.dens) {
  
  Nsp          <- ncol(init.dens)
  Nplot        <- nrow(init.dens)
  
  WhichMono    <- unlist(ifelse(rowSums(init.dens!=0)==1, apply(init.dens!=0, 1, which), rep(0, Nplot)))

  
  Dprime       <- matrix(rep(sapply(1:Nsp, function(s) mean(final.dens[WhichMono==s, s])), Nplot), nrow=Nplot, byrow=T)
  Dobserved    <- final.dens
  Dexpected    <- sweep(init.dens, 1, rowSums(init.dens), "/") * Dprime
  DeltaD       <- Dobserved - Dexpected
  
  Wprime       <- matrix(rep(sapply(1:Nsp, function(s) sum(final.yield[WhichMono==s, s]) / sum(final.dens[WhichMono==s, s])), Nplot), nrow=Nplot, byrow=T)
  Wobserved    <- ifelse(final.dens!=0, as.matrix(final.yield / final.dens), 0)
  Wexpected    <- Wprime
  DeltaW       <- Wobserved - Wexpected
  
  M            <- matrix(rep(sapply(1:Nsp, function(s) mean(final.yield[WhichMono==s, s])), Nplot), nrow=Nplot, byrow=T)
  Mmean        <- rowSums(M * (init.dens > 0)) / rowSums(init.dens > 0)
  

  dens.compl    <- rowSums((       Mmean/2/M  * (Wobserved + Wexpected) * DeltaD),na.rm = TRUE)
  dens.selec    <- rowSums(((1/2 - Mmean/2/M) * (Wobserved + Wexpected) * DeltaD),na.rm = TRUE)
  size.compl    <- rowSums(  (     Mmean/2/M  * (Dobserved + Dexpected) * DeltaW),na.rm = TRUE)
  size.selec    <- rowSums(((1/2 - Mmean/2/M) * (Dobserved + Dexpected) * DeltaW),na.rm = TRUE)
    
  Res    <- cbind(dens.compl, dens.selec, size.compl, size.selec)
  #rownames(Res) <- 1:Nplot
  Res           <- Res[WhichMono==0,]
  
  return(Res)
}
