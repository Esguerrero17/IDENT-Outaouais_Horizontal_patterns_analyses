#### Script to organize the R master data ####
## Sebastian Guerrero - January 2025 - Patch January 2026 - Patch November 2026
## here, I use the full master data 2024 (2026) to create the R master data to run 
## the different analyses 

#### Libraries ####

library(readxl)
library(openxlsx)
library(dplyr)
library(tidyr)

#### Data per year ####

## 2020 ##
names_column=c("plotID","soil_order","experiment","block","traitment","pattern","composition",        
  "pool_sp","tree ID","interior_tree","species","diameter","height",  
  "quality","comments_spring","comments_fall")

data_basic=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = "A1:K18605")
data_a=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("Z:AA"))
data_b=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("N:P"))
data_2020=cbind(data_basic,data_a,data_b)
remove(data_a,data_b)
names(data_2020)=names_column
data_2020$year=rep(2020,18604)
## 2021 ##
data_a=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("AB:AD"))
data_b=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("P"))
data_c=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("AH"))
data_2021=cbind(data_basic,data_a,data_b,data_c)
remove(data_a,data_b,data_c)
names(data_2021)=names_column
data_2021$year=rep(2021,18604)
## 2022 ##
data_a=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("AJ:AL"))
data_b=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("AI"))
data_c=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("AN"))
data_2022=cbind(data_basic,data_a,data_b,data_c)
remove(data_a,data_b,data_c)
names(data_2022)=names_column
data_2022$year=rep(2022,18604)
## 2023 ##
data_a=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("AR:AT"))
data_b=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("AQ"))
data_c=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("AV"))
data_2023=cbind(data_basic,data_a,data_b,data_c)
remove(data_a,data_b,data_c)
names(data_2023)=names_column
data_2023$year=rep(2023,18604)

## 2024 ##
data_a=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("BL:BM"))
data_b=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("BD"))
data_c=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("AZ"))
data_d=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("BE"))
data_2024=cbind(data_basic,data_a,data_b,data_c,data_d)
remove(data_a,data_b,data_c,data_d)
names(data_2024)=names_column
data_2024$year=rep(2024,18604)

## 2025 ##
data_a=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("CA:CB"))
data_b=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("BS"))
data_c=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("BP"))
data_d=read_xlsx("Master_Database_2026.xlsx", sheet = "Data_full_2026",range = cell_cols("BT"))
data_2026=cbind(data_basic,data_a,data_b,data_c,data_d)
remove(data_a,data_b,data_c,data_d)
names(data_2026)=names_column
data_2026$year=rep(2025,18604)

## 2026 ##

## all years ##

full_data=rbind(data_2020,data_2021,data_2022,data_2023,data_2024,data_2026)
remove(data_2020,data_2021,data_2022,data_2023,data_2024,data_basic)
write.xlsx(x=full_data,file="fulldata_2026.xlsx", sheetName="2020_2026")

#### end ####
