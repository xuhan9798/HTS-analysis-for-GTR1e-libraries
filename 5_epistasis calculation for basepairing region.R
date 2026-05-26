install.packages("RRNA")
library(RRNA)
library(tibble)
library(tidyr)
library(stringr)
library(dplyr)
library(ggplot2)
library(tidyverse)
library(writexl)
library(readxl)

#mean fitness of all mutations at each positon
Fit <- read.csv("D:/xxx/R9-2 single mut fitness.csv")[, 2:5]
avgfit <- matrix(NA, nrow= 116, ncol = 2)
avgfit[,1] <- c(1:116)
for (i in 1:116){
  avgfit[i,2] <- mean(Fit$fitness[((i-1)*3+1):((i-1)*3+3)])
}
colnames(avgfit) <- c("position", "meanfitness")
write.csv(avgfit, "D:/xxx/R9-2 mean single fitness")


#epistasis of wobble pair forming mutation - epitasis of basepair breaking mutation

#epistasis of basepair preserving mutations
Epi<- read_xlsx ("D:/xxx/SR3 epistasis.xlsx")
colnames(Epi)[1:2] = c("element1", "element2")

basepair <- read.csv("D:/xxx/bpepi.csv")
for (i in 1:42) {
  if (!is.na(basepair[i,1])) {
  ele1 <- paste(basepair$MUT.1[i], "A", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "T", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,3] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "T", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "A", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,4] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "G", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "C", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,5] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "C", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "G", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,6] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "T", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "G", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,8] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "G", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "T", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,9] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "A", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "C", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,10] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "C", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "A", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,11] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "A", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "G", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,13] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "G", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "A", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,14] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "C", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "T", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,15] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "T", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "C", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,16] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "T", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "T", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,17] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "C", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "C", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,18] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "G", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "G", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,19] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  
  ele1 <- paste(basepair$MUT.1[i], "A", sep = "")
  ele2 <- paste(basepair$MUT.2[i], "A", sep = "")
  if (any(Epi$element1 == ele1 & Epi$element2 == ele2, na.rm = TRUE)) {
    basepair[i,20] <- Epi$epistasis[Epi$element1 == ele1 & Epi$element2 == ele2]}
  }
}

basepair[,7] <- rowMeans(basepair[, 3:6], na.rm = TRUE)

basepair[,12] <- rowMeans(basepair[, 8:11], na.rm = TRUE)

basepair[,21] <- rowMeans(basepair[, 13:20], na.rm = TRUE)

write_xlsx(basepair,"D:/xxx/SR3_bp_epi.xlsx")

#make an edge addition file for cytoscape 
cyto <- read_xlsx("D:/UCSD/xxx/CYTO add5 edge.xlsx")
cyto <- mutate(cyto, key = str_c(cyto[[1]], cyto[[2]],sep = " (interacts with) "))
write_xlsx(cyto, "D:/xxx/CYTO add5 edge.xlsx")

#data for figure S8B
