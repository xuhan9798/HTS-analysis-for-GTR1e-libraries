#for sequences in SR3 that contain the true stem covariations or true core covariations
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
#here can be changed for any componenets in covariations to be tested
clulist <- nt$`SR3$names`[
  nt$V1 == "C" |
    nt$V4 == "A" |
    nt$V10 == "T" |
    nt$V14 == "G"
]
clusters <- SR3[SR3$names %in% clulist, ]

row.names(clusters) <- NULL

#clustering by their distance
clusters50 <- clusters[1:64,]
SH41 <- clusters50[1,2]

clusters50 <- mutate(clusters50, dtoSH41 = adist(clusters50[, 2], SH41))

a <- clusters50$names[clusters50$dtoSH41 >=  10]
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
tenpositions <- nt[nt$`SR3$names`%in% clulist50, c(1,2,5,11,15)]
clusterSH411rest <- clusters50$names[clusters50$dtoSH411 >= 10]
clusterSH411resttp <- tenpositions[tenpositions$`SR3$names` %in% clusterSH411rest,]

write_xlsx(clusters50, "D:/xxx/SH_containanySTEMmuts_TOP2281.xlsx")
write_xlsx(tenpositions, "D:/xxx/SH_whatareSTEMmuts_2.5RPM.xlsx")
write_xlsx(clusterLH1resttp, "D:/xxx/SHnocluSH411_whatareCOREmuts_2.5RPM.xlsx")

#network of sh4 and other distant sequences
clusters50 <- read_xlsx("D:/xxx/SH_top50containany10muts_34rpm.xlsx")

clusters50 <- mutate(clusters50, name = paste("SH", str_extract(clusters50[[1]], "(?<=^>)\\d+"), sep = ""), .before = 2)
clusters50 <- mutate(clusters50, freq = as.numeric(str_extract(clusters50[[1]], "[0-9.]+(?=$)")))

clu50nw <- clusters50[, c(2,4:60)]
colnames(clu50nw) <- sub("^dto", "", colnames(clu50nw))

cluSH41 <- clu50nw$name[clu50nw$SH41 <= 10]
clunoSH41 <- clu50nw$name[clu50nw$SH41 > 10]


clu50nwl <- pivot_longer(clu50nw, cols = 2:57, names_to = "seq2", values_to = "distance")
k <- as.numeric(sub("\\D+", "", clu50nwl$name)) != as.numeric(sub("\\D+", "", clu50nwl$seq2))
clu50nwl <- clu50nwl[k,]
min_pair <- pmin(clu50nwl$name, clu50nwl$seq2)
max_pair <- pmax(clu50nwl$name, clu50nwl$seq2)
clu50nwl <- clu50nwl[!duplicated(paste(min_pair, max_pair, sep = "||")), ]

clu50nwl <- mutate(clu50nwl, clu = NA)
clu50nwl$clu[clu50nwl$name %in% cluSH41] = "cluSH41"
clu50nwl$clu[clu50nwl$name %in% clunoSH41] = "no"

write_xlsx(clu50nwl, "D:/xxx/SH_STEMnetworkplot_TOP2281.xlsx")

#data for Figure S10 and figure 2 net works