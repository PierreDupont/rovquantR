#library(rovquantR)
library(readxl)
library(dplyr)
library(purrr)
library(sf)
library(methods)

#==================================================
# User settings
#==================================================

key <- "DNAID (Prøve)"


#==================================================
# Step 1: COMPARE RAW FILES
#==================================================

df1 <- suppressWarnings(readMostRecent(
  path = "C:/Users/pidu/AQEG Dropbox/AQEG Team Folder/RovQuant/bear/2025/Data",
  extension = ".xls",
  pattern = "DNA")) 

df2 <- suppressWarnings(readMostRecent(
  path = "C:/Users/pidu/AQEG Dropbox/AQEG Team Folder/RovQuant/bear/2026/Data",
  extension = ".xls",
  pattern = "DNA"))

results <- compareRovbaseData( df1,
                               df2, 
                               keys = "DNAID (Prøve)",
                               print.report = TRUE)



#==================================================
# Step 2: FILTER USING OLD FUNCTION
#==================================================

##-- LOAD FLAGGED SAMPLES
flagged <- read.csv("C:/Users/pidu/AQEG Dropbox/AQEG Team Folder/RovQuant/bear/2026/CHECKS/Data/sampsDiscard.csv",sep = ";")
dim(flagged)

## IDENTIFY ADDITIONAL SAMPLES