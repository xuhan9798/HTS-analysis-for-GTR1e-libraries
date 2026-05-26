library(tibble)
library(tidyr)
library(stringr)
library(dplyr)
library(ggplot2)
library(tidyverse)
library(writexl)
library(readxl)
setwd('D:/xxx')
data <- lapply(c("SR3trimmed.fasta"), read.csv, header = FALSE, stringsAsFactors = FALSE, row.names = NULL)
df <- do.call(rbind.data.frame, data)
data0 <- lapply(c("R0trimmed.fasta"), read.csv, header = FALSE, stringsAsFactors = FALSE, row.names = NULL)
df0 <- do.call(rbind.data.frame, data0)

SR3 <- df[seq(1, nrow(df), 2), , drop(FALSE)]
SR3[ ,2] <- df[seq(2, nrow(df), 2),,drop(FALSE)]

SR3_0 <- df0[seq(1, nrow(df0), 2), , drop(FALSE)]
SR3_0[ ,2] <- df0[seq(2, nrow(df0), 2),,drop(FALSE)]

colnames(SR3) = c("names", "sequences")
rownames(SR3) <- NULL
colnames(SR3_0) = c("names", "sequences")
rownames(SR3_0) <- NULL

# keep only 116nt reads
SR3 <- as.data.frame (SR3[!SR3$sequences == "",])
SR3<- as.data.frame(SR3[str_length(SR3[,2])== 116,])
SR3_0 <- as.data.frame (SR3_0[!SR3_0$sequences == "",])
SR3_0<- as.data.frame(SR3_0[str_length(SR3_0[,2])== 116,])


#separate each position into 116 columns and count the numbers of reads/frequency that are A/G/C/T at each position
nt <- as.data.frame(str_split_fixed(SR3$sequences, "", 116))
nt <- mutate(nt, SR3$names, .before = V1)
ct <- as.data.frame(NULL)
for (i in {2:117}) {ct [1,i-1] <-as.data.frame(sum(nt[,i] == "A"))
ct [2, i-1] <-as.data.frame(sum(nt[,i] == "G"))
ct [3, i-1] <-as.data.frame(sum(nt[,i] == "C"))
ct [4, i-1] <-as.data.frame(sum(nt[,i] == "T"))
}
colnames(ct)<- c(1:116)
rownames(ct) <- c("A", "G", "C", "T")
nseq <- nrow(nt)

nt0 <- as.data.frame(str_split_fixed(SR3_0$sequences, "", 116))
nt0 <- mutate(nt0, SR3_0$names, .before = V1)
#nseq0 <- nrow(nt0)

nt0s <- nt0[1:2000000,] #count only first 2000000 reads
nseq0s <- nrow(nt0s)
ct0 <- as.data.frame(NULL)
for (i in {2:117}) {ct0 [1,i-1] <-as.data.frame(sum(nt0s[,i] == "A"))
ct0 [2, i-1] <-as.data.frame(sum(nt0s[,i] == "G"))
ct0 [3, i-1] <-as.data.frame(sum(nt0s[,i] == "C"))
ct0 [4, i-1] <-as.data.frame(sum(nt0s[,i] == "T"))
}
colnames(ct0)<- c(1:116)
rownames(ct0) <- c("A", "G", "C", "T")



ct2<- ct [1:4,]/nseq
rownames(ct2) <- c("A", "G", "C", "T")
ct2<- mutate(ct2, nucleotides = row.names(ct2), .before = 1)

ct2_0<- ct0 [1:4,]/nseq0s
rownames(ct2_0) <- c("A", "G", "C", "T")
ct2_0<- mutate(ct2_0, nucleotides = row.names(ct2_0), .before = 1)

write_xlsx (ct2_0,'D:/R0 nulceotides frequency.xlsx') #data for figure S5
  

#single mutation track
allmut <- paste(rep(c(1:116), each = length(c("A", "G", "C", "T"))), c("A", "G", "C", "T"), sep = "")
l <- length(allmut)
sinfreq <- as.data.frame(NULL)
sinfreq[1,1:l] <- allmut
for (n in {1:l}) {
  i <- gsub("[^[:digit:]]", "", sinfreq[1,n])
  j <- gsub("[[:digit:]]", "", sinfreq[1,n])
  sinfreq[2,n] <- ct2[j,i]
}
colnames(sinfreq) <- allmut
sinfreq <- mutate(sinfreq, rounds = c("SR3", "SR3"), .before = 1)

sinfreq0 <- as.data.frame(NULL)
sinfreq0 [1,1:l] <- allmut
for (n in {1:l}) {
  i <- gsub("[^[:digit:]]", "", sinfreq0[1,n])
  j <- gsub("[[:digit:]]", "", sinfreq0[1,n])
  sinfreq0[2,n] <- ct2_0[j,i]
}
colnames(sinfreq0) <- allmut
sinfreq0 <- mutate(sinfreq0, rounds = c("R0", "R0"), .before = 1)

write_xlsx (sinfreq,'D:/xxx/SR3 single frequency.xlsx')
write_xlsx (sinfreq0,'D:/xxx/R0 single frequency.xlsx')
#single mutation ends here

#get all mutants and remove wt
sinmutfreq <- sinfreq[, sinfreq[2, ] < 0.5]
sinmutfreq <- sinmutfreq[,sinmutfreq[1,] != "84C"]
sinmutfreq <- mutate(sinmutfreq, "84T" = sinfreq[,"84T"] , .before = "85G")
allmut2<- colnames(sinmutfreq)
l2 <- length(allmut2)

sinmutfreq <- sinfreq[,allmut2]
write.table(allmut2, "mutation list.csv", col.names = FALSE, row.names = FALSE)

#standardize to R0
#sinfreq0 == r0 now, sinmutfreq for r9, startfreq for r0_remove_wt, stdsinmutfreq for r9/r0

colnames(sinfreq0)[2:465] <-allmut
startfreq <- sinfreq0[,allmut2]
stdsinmutfreq <- as.data.frame(NULL)
stdsinmutfreq [1:l2,1] <- allmut2
stdsinmutfreq[1:l2,2] <- as.numeric(sinmutfreq[2,1:l2]) /as.numeric(startfreq[2,1:l2])
colnames(stdsinmutfreq) <- c("positions","freqency")
write.csv(stdsinmutfreq, "D:/xxx/SR3 mut singlefreq std.csv")

#covariations
#conum0 for r0, conum for r9, nt0s for r0 , nseq0s for r0 
conum0<- matrix(NA, nrow= l2, ncol = l2)
conum0[1:l2,1] <-allmut2
for (a in 1:(l2-1)) {
  i <- gsub("[^[:digit:]]", "", conum0[a,1])
  j <- gsub("[[:digit:]]", "", conum0[a,1])
  for (b in (a+1):l2) {
    m <- gsub("[^[:digit:]]", "", conum0[b,1])
    n <- gsub("[[:digit:]]", "", conum0[b,1])
    if (i != m)
    {conum0[a,b] <- sum(nt0s[,as.numeric(i)+1] == j & nt0s[,as.numeric(m)+1] == n)}
  }
}
subconum0 <- conum0[1:l2, 2:l2]
subconum0 <- apply(subconum0, 2, as.numeric)
cofreq0 <- subconum0/nseq0s
row.names(cofreq0) <- allmut2
colnames(cofreq0) <- allmut2[-1]

write.csv (cofreq0, "r0 covariation frequency.csv")
write.csv (conum0, "r0 covariation.csv")

conum <- matrix(NA, nrow= l2, ncol = l2)
conum [1:l2,1] <-allmut2
for (a in 1:(l2-1)) {
  i <- gsub("[^[:digit:]]", "", conum[a,1])
  j <- gsub("[[:digit:]]", "", conum[a,1])
  for (b in (a+1):l2) {
    m <- gsub("[^[:digit:]]", "", conum[b,1])
    n <- gsub("[[:digit:]]", "", conum[b,1])
    if (i != m)
    {conum[a,b] <- sum(nt[,as.numeric(i)+1] == j & nt[,as.numeric(m)+1] == n)}
  }
}
subconum <- conum[1:l2, 2:l2]
subconum <- apply(subconum, 2, as.numeric)
cofreq <- subconum/nseq
row.names(cofreq) <- allmut2
colnames(cofreq) <- allmut2[-1]

#standerdize cofreq r9/r0
stdcofreq <-data.frame(matrix(nrow = l2, ncol = (l2-1)))
row.names(stdcofreq) <- allmut2
colnames(stdcofreq) <- allmut2[-1]
for (i in 1:l2) {
  for (j in 1:(l2-1) ) {
    stdcofreq[i,j] <- cofreq[i,j] / cofreq0 [i,j]
  }
}

#covariation Fab/(Fa*Fb)

stdcoeffect <- data.frame(matrix(nrow = l2, ncol = (l2-1)))
row.names(stdcoeffect) <- allmut2
colnames(stdcoeffect) <- allmut2[-1]
rownames(stdsinmutfreq) <- stdsinmutfreq$positions
for (n in 1:(l2-1)) {
  i <- allmut2[n]
  for (j in allmut2[(n+1):l2]) {
    stdcoeffect[i,j] <- stdcofreq[i,j]/(as.numeric(stdsinmutfreq[i,2])*as.numeric(stdsinmutfreq[j,2]))
  }
}

write.csv(stdcoeffect, "SR3 std covariation effects.csv") 


#long table 
stdcoeffect <- read.csv("R9-1 std covariation effects.csv")
colnames(stdcoeffect) <- allmut2
stdcoeffect <- stdcoeffect[, 2:348]
mdata <- mutate(stdcoeffect, element1 = allmut2, .before = 1)
mdata <- pivot_longer(mdata, cols = 2:all_of(l2), names_to = "element2", values_to = "effects")
mdata <- drop_na(mdata)
write.csv(mdata, "D:/xxx/R9-1 std covariation effects long.csv")


