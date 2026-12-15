init.dens <- pred_abund
final.dens <- abundances_tr
final.yield <- prod_sp_y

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

densize_sp <- function(init.dens, final.dens, final.yield, germ.dens) {
  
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
  
  
  dens.compl    <- (       Mmean/2/M  * (Wobserved + Wexpected) * DeltaD)
  dens.compl    <- dens.compl[WhichMono==0,]
  dens.compl$plotID  <- row.names(dens.compl) 
  dens.selec    <- ((1/2 - Mmean/2/M) * (Wobserved + Wexpected) * DeltaD)
  dens.selec    <- dens.selec[WhichMono==0,]
  dens.selec$plotID  <- row.names(dens.selec) 
  size.compl    <- (     Mmean/2/M  * (Dobserved + Dexpected) * DeltaW)
  size.compl    <- size.compl[WhichMono==0,]
  size.compl$plotID  <- row.names(size.compl) 
  size.selec    <- ((1/2 - Mmean/2/M) * (Dobserved + Dexpected) * DeltaW)
  size.selec    <- size.selec[WhichMono==0,]
  size.selec$plotID  <- row.names(size.selec) 
  
  dens.compl <- pivot_longer(
    dens.compl,
    cols = 1:4,
    names_to = "species",
    values_to = "dens_CE"
  )
  
  dens.selec <- pivot_longer(
    dens.selec,
    cols = 1:4,
    names_to = "species",
    values_to = "dens_SE"
  )
  
  size.compl <- pivot_longer(
    size.compl,
    cols = 1:4,
    names_to = "species",
    values_to = "size_CE"
  )
  
  size.selec <- pivot_longer(
    size.selec,
    cols = 1:4,
    names_to = "species",
    values_to = "size_SE"
  )
  
  
  Res    <- cbind(dens.compl, dens.selec[,3], size.compl[,3], size.selec[,3])
  Res$status <- rowSums(Res[3:6]) 
  Res <- filter(Res, !status==0)
  Res <- Res[,-7]
  Res$size.ef <- Res$size_CE+Res$size_SE
  Res$dens.ef <- Res$dens_CE+Res$dens_SE
  return(Res)
}
