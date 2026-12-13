## Analyzing the effect of competition index on growth and survival across patterns ##
## Sebastian Guerrero - December 2026

##----------libraries--------------

library(readxl)
library(openxlsx)
library(dplyr)
library(tidyr)
library(ggplot2)
library(forcats)
require(factoextra)
library(RColorBrewer)
library(lme4)
library(data.table)
library(remotes)
library(compInd)

##---- required data ----
full_data <- read_xlsx("fulldata_2025.xlsx")
full_data$experiment <- as.factor(full_data$experiment)
exp3b <- filter(full_data, experiment=="3b") ## 120 plots

#### productivity: basal area and stem biomass (kg) ####

#exp3b=filter(exp3b,!quality==6) ## excluding dead trees
exp3b <- filter(exp3b,interior_tree=="yes") ## excluding border trees
exp3b$year <-  as.factor(exp3b$year)
exp3b$G <- (pi*(exp3b$diameter/1000)^2)/4

## here we use D²H*WD from tobner et al. 2016
## species' WD by Tobner et al., 2020

species <- levels(as.factor(exp3b$species))
WD <- data.frame(species,WD=c(623,530,381,610)) 

exp3b <- exp3b%>%left_join(WD)
exp3b$SB <- (((exp3b$diameter/1000)^2)*(exp3b$height/100)*exp3b$WD)

## ---- calculating competition index ----

ind_coord <- read_xlsx("patterns_coordinates.xlsx")

ind_coord$pattern <- as.factor(ind_coord$pattern)

patterns <- levels(ind_coord$pattern)
neigh50 <- list()
for (i in patterns){
  
  pattern_i <- filter(ind_coord, pattern==i)
  near_list <- nearNeighb(pattern_i[,c("x","y")], radius = 50)
  pattern_i$neigh_50 <- sapply(near_list, nrow)
  
  neigh50[[i]] <- pattern_i

  }
  

neigh50_patterns<- rbind(neigh50$Reg, neigh50$Rand, neigh50$Com)
neigh50_patterns$treatment <- as.factor(neigh50_patterns$treatment)
 neigh50_patterns <- neigh50_patterns[c(5,9,20)]
exp3b <- exp3b %>% left_join(neigh50_patterns) 

##---- competition effect on growth - 2025 ---- 

exp3b_2025 <- filter(exp3b, year=="2025") 
exp3b_2025 

## splitting data by patterns but without species
ggplot(exp3b_2025, aes(x=neigh_50, y=SB, colour = pattern))+
  geom_point()

