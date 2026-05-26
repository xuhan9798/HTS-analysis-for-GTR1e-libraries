library(tibble)
library(tidyr)
library(stringr)
library(dplyr)
library(ggplot2)
library(tidyverse)
record <- c()
#manually repeat for each round, to make sure more than 1M reads that meet quality are included 
setwd('E:/HTSGTR/FastqFiles/SR3')
df <- read.csv (file = "SR3_S20_L006_R1_001.fastq")
SR3 <- df[seq(1, nrow(df), 4), , drop(FALSE)]
colnames(SR3) = "sequences"
rownames(SR3) <- NULL
SR3<-as.data.frame(str_split_fixed(SR3$sequences, "ATGTAAGTCTCAACTCC",2)) #NO 3'CR, full seq in col V1, preserved;
SR3<-as.data.frame(str_split_fixed(SR3$V1, "ATCACCGCCTTGTAT",2))  #no 5'CR, full seq in col V1, removed.
SR3 <- as.data.frame(SR3$V2)
colnames(SR3) = "trimmedseq"
SR3 <- as.data.frame (SR3[!SR3$trimmedseq == "",])
SR3<- as.data.frame(SR3[!str_length(SR3[,1])< 100,])
SR3<- as.data.frame(SR3[!str_length(SR3[,1])> 120,])
colnames(SR3) = "trimmedseq"
SR3T <- add_column(SR3,name = paste(">", rownames(SR3), sep = ""), .before = "trimmedseq")
SR3T <- unite(SR3T, name, trimmedseq, col = "seq", sep="/")
SR3T <- separate_longer_delim(SR3T, seq, "/")
record <- c(record, paste("SR3",nrow(SR3), sep = "/"))
write.table(SR3T, "D:/xxx/SR3trimmed.fasta", row.names = FALSE,col.names = FALSE,quote = FALSE)

write.table(record, "D:/xxx/reads number.txt")

#use Fastaptamer2.0 to count reads and rank sequences, leading to files "R9-1trimmed-count.fasta" (R9-1, R9-2 and SR3)