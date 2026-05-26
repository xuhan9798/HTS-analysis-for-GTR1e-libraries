#all sequences that contain any of the ten mutations with more than 50 reads in SHround3
setwd('D:/xxx')
data <- lapply(c("SR3trimmed-count.fasta"), read.csv, header = FALSE, stringsAsFactors = FALSE, row.names = NULL)
df <- do.call(rbind.data.frame, data)
SR3 <- df[seq(1, nrow(df), 2), , drop(FALSE)]
SR3[ ,2] <- df[seq(2, nrow(df), 2),,drop(FALSE)]
colnames(SR3) = c("names", "sequences")
rownames(SR3) <- NULL
SR3 <- as.data.frame (SR3[!SR3$sequences == "",])
SR3<- as.data.frame(SR3[str_length(SR3[,2])== 116,])
nt <- as.data.frame(str_split_fixed(SR3$sequences, "", 116))
nt <- mutate(nt, SR3$names, .before = V1)

clulist <- nt$`SR3$names`[
  nt$V19 == "T" |
    nt$V20 == "C" |
    nt$V23 == "G" |
    nt$V24 == "A" |
    nt$V31 == "G" |
    nt$V43 == "A" |
    nt$V47 == "G" |
    nt$V72 == "G" |
    nt$V96 == "A" |
    nt$V99 == "G"
]
clusters <- SR3[SR3$names %in% clulist, ]

row.names(clusters) <- NULL

#clustering by their distance
clusters50 <- clusters[1:72,]
SH4 <- "GCACGGGATGGTCATTGATCTGGACAGCCCGGACAACTGCTGACCAGTTCATAGACGCTGATGTTCTGAGTGTCGCCCCTAACTATCTAGGGGATACTGCAGAACCTTGCTCGTGC"
LL2 <- clusters50[1,2]
LH3 <- clusters50[2,2]

clusters50 <- mutate(clusters50, dtoSH4 = adist(clusters50[, 2], SH4))
clusters50 <- mutate(clusters50, dtoLL2 = adist(clusters50[, 2], LL2))
clusters50 <- mutate(clusters50, dtoLH3 = adist(clusters50[, 2], LH3))

clustersh4 <- clusters50$names[clusters50$dtosh4 <= 10]

a <- clusters50$names[clusters50$dtoSH4 >=  10]
la <- length(a)
for (i in 1:la) {
  m <- a[i]
  rn <- row.names(clusters50)[clusters50$names == m]
  sn <- str_extract(clusters50[rn,1], "(?<=^>)\\d+")
  dseq <- clusters50[rn,2]
  nd <-paste("dtoSH",sn,sep = "")
  clusters50[[nd]] <- adist(clusters50[,2], dseq)
}

clulist50 <- clusters50$names
tenpositions <- nt[nt$`SR3$names`%in% clulist50, c(1,20,21,24,25,32,44,48,73,97,100)]
clusterLH1rest <- clusters50$names[clusters50$dtoLH1 >= 10]
clusterLH1resttp <- tenpositions[tenpositions$`SR3$names` %in% clusterLH1rest,]

write_xlsx(clusters50, "D:/xxx/SH_top50containany10muts_34rpm.xlsx")
write_xlsx(tenpositions, "D:/xxx/SH_top50whatare10muts.xlsx")
write_xlsx(clusterLH1resttp, "D:/xxx/SHnocluSH1_top50whatare10muts.xlsx")

#network of sh4 and other distant sequences
clusters50 <- read_xlsx("D:/xxx/SH_top50containany10muts.xlsx")

clusters50 <- mutate(clusters50, name = paste("SH", str_extract(clusters50[[1]], "(?<=^>)\\d+"), sep = ""), .before = 2)
clusters50 <- mutate(clusters50, freq = as.numeric(str_extract(clusters50[[1]], "[0-9.]+(?=$)")))

clu50nw <- clusters50[, c(2,4:22)]
colnames(clu50nw) <- sub("^dto", "", colnames(clu50nw))

clush4 <- clu50nw$name[clu50nw$SH4<= 10]
clunosh4 <- clu50nw$name[clu50nw$SH4> 10]


clu50nwl <- pivot_longer(clu50nw, cols = 2:19, names_to = "seq2", values_to = "distance")
k <- as.numeric(sub("\\D+", "", clu50nwl$name)) != as.numeric(sub("\\D+", "", clu50nwl$seq2))
clu50nwl <- clu50nwl[k,]
min_pair <- pmin(clu50nwl$name, clu50nwl$seq2)
max_pair <- pmax(clu50nwl$name, clu50nwl$seq2)
clu50nwl <- clu50nwl[!duplicated(paste(min_pair, max_pair, sep = "||")), ]

clu50nwl <- mutate(clu50nwl, clu = NA)
clu50nwl$clu[clu50nwl$name %in% clush4] = "clush4"
clu50nwl$clu[clu50nwl$name %in% clunosh4] = "no"

write_xlsx(clu50nwl, "D:/xxx/SH_networkplot_34rpm.xlsx")

#data for ploting figure S9