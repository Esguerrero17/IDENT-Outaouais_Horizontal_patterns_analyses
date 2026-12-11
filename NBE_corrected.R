## Step 1
options(scipen = 999)
# Identify monocultures
experiment_design=abundances_exp3b_reg
monocultures <- apply(abundances_exp3b_reg, 1, function(i) sum(i>0))
n_sp <- monocultures
monocultures <- monocultures == 1

# Get features per monoculture
measured_feature=prod_sp_3b_reg[2:5]
measured_feature[measured_feature == 0] <- NA
if(is.data.frame(measured_feature) == TRUE) {
  
  monocultures_features <- measured_feature[monocultures == TRUE, ]
  monocultures_features[monocultures_features == 0] <- NA
  monocultures_mean <- colMeans(monocultures_features, na.rm = TRUE)
  
} else if(is.numeric(measured_feature) == TRUE) {
  
  monocultures_features <- measured_feature[monocultures == TRUE]
  monocultures_frame <- experiment_design[monocultures == TRUE,]
  monocultures_frame[monocultures_frame == 1] <- monocultures_features
  monocultures_frame[monocultures_frame == 0] <- NA
  monocultures_mean <- colMeans(monocultures_frame, na.rm = TRUE)
  
}

## Step2
# Expected community features
monocultures_mean
#expected <- experiment_design * monocultures_mean
expected <- sweep(experiment_design,2,monocultures_mean,'*')
expected[expected == 0] <- NA

## Step3
# Define observed and predicted
plot <- data.table(plot = rownames(experiment_design),
                   nsp = n_sp,
                   CE = NA,
                   SE = NA,
                   NE = NA)
str(expected)
## Step 4
# Estimate NBE
idplots <- unique(plot$plot)

for(i in 1:length(idplots)) {
  
  # Number of species
  Y <- na.exclude(as.numeric(measured_feature[i,]))
  M <- (na.exclude(as.numeric(expected[i,])))
  N <- n_sp[i]
  dRY <- ((Y/M)/N) - (1/N)
  covar <- sum((dRY-mean(dRY)) * (M*N-mean(M*N)))/N
  SE <- N*covar
  CE <- N*mean(dRY)*mean(M*N)
  NE <- SE + CE
  
  plot$NE[i] <- NE
  plot$CE[i] <- CE
  plot$SE[i] <- SE
  
}

plot

#### corrected function ####

experiment_design <- abundances_tr
measured_feature <- prod_sp_y



NBE <- function(experiment_design, measured_feature) {
  
  # Test for failures
  if(is.data.frame(measured_feature) == TRUE) {
    if(!all.equal(dim(experiment_design), dim(measured_feature))) {
      stop("Dimentions between datasets does not match")
    }
  } else if(is.numeric(measured_feature)) {
    if(!all.equal(dim(experiment_design)[1], length(measured_feature))) {
      stop("The number of plots among the design and measured features does not match")
    }
  }
  
  ## Step 1
  options(scipen = 999)
  # Identify monocultures
  monocultures <- apply(experiment_design, 1, function(i) sum(i>0))
  n_sp <- monocultures
  monocultures <- monocultures == 1
  
  # Get features per monoculture
  if(is.data.frame(measured_feature) == TRUE) {
    
    monocultures_features <- measured_feature[monocultures == TRUE, ]
    monocultures_features[monocultures_features == 0] <- NA
    monocultures_mean <- colMeans(monocultures_features, na.rm = TRUE)
    
  } else if(is.numeric(measured_feature) == TRUE) {
    
    monocultures_features <- measured_feature[monocultures == TRUE]
    monocultures_frame <- experiment_design[monocultures == TRUE,]
    monocultures_frame[monocultures_frame == 1] <- monocultures_features
    monocultures_frame[monocultures_frame == 0] <- NA
    monocultures_mean <- colMeans(monocultures_frame, na.rm = TRUE)
    
  }
  
  ## Step2
  # Expected community features
  expected <- sweep(experiment_design,2,monocultures_mean,'*')
  expected[expected == 0] <- NA
  
  ## Step3
  # Define observed and predicted
  plot <- data.table(plot = rownames(experiment_design),
                     nsp = n_sp,
                     CE = NA,
                     SE = NA,
                     NE = NA)
  
  ## Step 4
  # Estimate NBE
  idplots <- unique(plot$plot)
  
  for(i in 1:length(idplots)) {
    
    # Number of species
    Y <- na.exclude(as.numeric(measured_feature[i,]))
    M <- (na.exclude(as.numeric(expected[i,])))
    N <- n_sp[i]
    dRY <- ((Y/M)/N) - (1/N)
    covar <- sum((dRY-mean(dRY)) * (M*N-mean(M*N)))/N
    SE <- N*covar
    CE <- N*mean(dRY)*mean(M*N)
    NE <- SE + CE
    
    plot$NE[i] <- NE
    plot$CE[i] <- CE
    plot$SE[i] <- SE
    
  }
  
  return(plot)
  
}

#### test: 2024 ####

## Regular pattern
data_exp3b_reg=filter(abundances$`3b`, treatment=="Reg")

abundances_metadata3b_reg = data_exp3b_reg[c(1, 6, 7)]
abundances_exp3b_reg = abundances_metadata3b_reg %>% pivot_wider(
  names_from = species, values_from = abundance, values_fill = list(abundance = 0)) %>% as.data.frame()
row.names(abundances_exp3b_reg)=abundances_exp3b_reg$plotID
abundances_exp3b_reg=abundances_exp3b_reg[,2:5]/36
## productivity 
sp_3b_24_reg=filter(sp_3b_24, treatment=="Reg")
prod_3b_reg=sp_3b_24_reg[c(2,8,12)]
prod_sp_3b_reg = prod_3b_reg  %>% pivot_wider(
  names_from = species, values_from = SB_ha, values_fill = list(SB_ha = 0)) %>% as.data.frame()
row.names(prod_sp_3b_reg)=prod_sp_3b_reg$plotID
prod_sp_3b_reg[prod_sp_3b_reg == 0] <- NA
NBE_reg_24=NBE(experiment_design = abundances_exp3b_reg, measured_feature = prod_sp_3b_reg[,2:5])

## random pattern
data_exp3b_rand=filter(abundances$`3b`, treatment=="Rand")

abundances_metadata3b_rand = data_exp3b_rand[c(1, 6, 7)]
abundances_exp3b_rand = abundances_metadata3b_rand %>% pivot_wider(
  names_from = species, values_from = abundance, values_fill = list(abundance = 0)) %>% as.data.frame()
row.names(abundances_exp3b_rand)=abundances_exp3b_rand$plotID
abundances_exp3b_rand=abundances_exp3b_rand[,2:5]/36
## productivity 
sp_3b_24_rand=filter(sp_3b_24, treatment=="Rand")
prod_3b_rand=sp_3b_24_rand[c(2,8,12)]
prod_sp_3b_rand = prod_3b_rand  %>% pivot_wider(
  names_from = species, values_from = SB_ha, values_fill = list(SB_ha = 0)) %>% as.data.frame()
row.names(prod_sp_3b_rand)=prod_sp_3b_rand$plotID
prod_sp_3b_rand[prod_sp_3b_rand == 0] <- NA
NBE_rand_24=NBE(experiment_design = abundances_exp3b_rand, measured_feature = prod_sp_3b_rand[,2:5])

## complex pattern
data_exp3b_com=filter(abundances$`3b`, treatment=="Com")

abundances_metadata3b_com = data_exp3b_com[c(1, 6, 7)]
abundances_exp3b_com = abundances_metadata3b_com %>% pivot_wider(
  names_from = species, values_from = abundance, values_fill = list(abundance = 0)) %>% as.data.frame()
row.names(abundances_exp3b_com)=abundances_exp3b_com$plotID
abundances_exp3b_com=abundances_exp3b_com[,2:5]/36
## productivity 
sp_3b_24_com=filter(sp_3b_24, treatment=="Com")
prod_3b_com=sp_3b_24_com[c(2,8,12)]
prod_sp_3b_com = prod_3b_com  %>% pivot_wider(
  names_from = species, values_from = SB_ha, values_fill = list(SB_ha = 0)) %>% as.data.frame()
row.names(prod_sp_3b_com)=prod_sp_3b_com$plotID
prod_sp_3b_com[prod_sp_3b_com == 0] <- NA
NBE_com_24=NBE(experiment_design = abundances_exp3b_com, measured_feature = prod_sp_3b_com[,2:5])






