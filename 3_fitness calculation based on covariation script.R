setwd('D:/xxx/fitness')
# calculate wt enrichment from r0 to r9
wt <- setdiff(allmut, allmut2)
write.table(wt, "wt list.csv", col.names = FALSE, row.names = FALSE)

allmut <- paste(rep(c(1:116), each = length(c("A", "G", "C", "T"))), c("A", "G", "C", "T"), sep = "")
l <- length(allmut)
wt<- as.character(read.table("wt list.csv")[,2]) 
allmut2 <- as.character(read.table("mutation list.csv")[,2])
l2 <- length(allmut2)

sinfreq <- read.csv("D:/xxx/R9-2 single frequency.csv")[,3:466]
colnames(sinfreq) <- allmut

sinfreq0 <- read.csv("D:/xxx/R0 single frequency.csv")[,3:466]
colnames(sinfreq0) <- allmut


wt0freq <- sinfreq0[,wt]
wt9freq <- sinfreq[,wt]
stdwt9freq <- as.data.frame(NULL)
stdwt9freq [1:116,1] <- wt
stdwt9freq[1:116,2] <- as.numeric(wt9freq[2,1:116]) /as.numeric(wt0freq[2,1:116])
colnames(stdwt9freq) <- c("positions","freqency")

# calculate fitness -- log2(stdfreq mut/wt)
Fitness <- cbind(stdsinmutfreq, rep(stdwt9freq$freqency, each = 3))
colnames(Fitness) = c("Positions", "mutstdfrequency", "wtstdfrequency")
Fitness <- mutate(Fitness, fitness = log2(Fitness$mutstdfrequency/Fitness$wtstdfrequency))
write.csv(Fitness, "SR3 single mut fitness.csv")



# wt cofreq std
wtconum0<- matrix(NA, nrow= 116, ncol = 116)
wtconum0[1:116,1] <- wt
for (a in 1:115) {
  i <- gsub("[^[:digit:]]", "", wtconum0[a,1])
  j <- gsub("[[:digit:]]", "", wtconum0[a,1])
  for (b in (a+1):116) {
    m <- gsub("[^[:digit:]]", "", wtconum0[b,1])
    n <- gsub("[[:digit:]]", "", wtconum0[b,1])
    if (i != m)
    {wtconum0[a,b] <- sum(nt0s[,as.numeric(i)+1] == j & nt0s[,as.numeric(m)+1] == n)}
  }
}
subwtconum0 <- wtconum0[1:116, 2:116]
subwtconum0 <- apply(subwtconum0, 2, as.numeric)
wtcofreq0 <- subwtconum0/nseq0s
row.names(wtcofreq0) <- wt
colnames(wtcofreq0) <- wt[-1]



wtconum <- matrix(NA, nrow= 116, ncol = 116)
wtconum [1:116,1] <- wt
for (a in 1:115) {
  i <- gsub("[^[:digit:]]", "", wtconum[a,1])
  j <- gsub("[[:digit:]]", "", wtconum[a,1])
  for (b in (a+1):116) {
    m <- gsub("[^[:digit:]]", "", wtconum[b,1])
    n <- gsub("[[:digit:]]", "",wtconum[b,1])
    if (i != m)
    {wtconum[a,b] <- sum(nt[,as.numeric(i)+1] == j & nt[,as.numeric(m)+1] == n)}
  }
}
subwtconum <- wtconum[1:116, 2:116]
subwtconum <- apply(subwtconum, 2, as.numeric)
wtcofreq <- subwtconum/nseq
row.names(wtcofreq) <- wt
colnames(wtcofreq) <- wt[-1]


stdwtcofreq <-data.frame(matrix(nrow = 116, ncol = 115))
row.names(stdwtcofreq) <- wt
colnames(stdwtcofreq) <- wt[-1]
for (i in 1:116) {
  for (j in 1:115 ) {
    stdwtcofreq[i,j] <- wtcofreq[i,j] / wtcofreq0 [i,j]
  }
}
write.csv(stdwtcofreq, "D:/xxx/SR3 wt std cofreqency.csv")

stdwtcofreq <- read.csv("D:/xxx/R9-2 wt std cofreqency.csv")[,2:116]
row.names(stdwtcofreq) <- wt
colnames(stdwtcofreq) <- wt[-1]

# wt coeffect
wtstdcoeffect <- data.frame(matrix(nrow = 116, ncol = 115))
row.names(wtstdcoeffect) <- wt
colnames(wtstdcoeffect) <- wt[-1]
rownames(stdwt9freq) <- stdwt9freq$positions
for (n in 1:115) {
  i <- wt[n]
  for (j in wt[(n+1):116]) {
    wtstdcoeffect[i,j] <- stdwtcofreq[i,j]/(as.numeric(stdwt9freq[i,2])*as.numeric(stdwt9freq[j,2]))
  }
}
write.csv(wtstdcoeffect, "R9-2 wt std coeffects.csv")

wtstdcoeffect <- read.csv("R9-2 wt std coeffects.csv")[2:116]
row.names(wtstdcoeffect) <- wt
colnames(wtstdcoeffect) <- wt[-1]

coeffectwt <- mutate(wtstdcoeffect, element1 = wt, .before = 1)
coeffectwt <- pivot_longer(coeffectwt, cols = 2:116, names_to = "element2", values_to = "effects")
coeffectwt <- drop_na(coeffectwt)

#mut co effect
stdcoeffect <-read.csv("D:/xxx/R9-2 std covariation effects.csv")[,2:348]
colnames(stdcoeffect) <- allmut2[-1]
rownames(stdcoeffect) <- allmut2

coeffectmut <- mutate(stdcoeffect, element1 = allmut2, .before = 1)
coeffectmut <- pivot_longer(coeffectmut, cols = 2:all_of(l2), names_to = "element2", values_to = "effects")
coeffectmut <- drop_na(coeffectmut)

#Epiatasis
coeffectmut <- mutate(
  coeffectmut,
  index = str_c(
    str_remove_all(coeffectmut[[1]], "\\D"),
    str_remove_all(coeffectmut[[2]], "\\D"),
    sep = "-"
  )
)
coeffectwt <- mutate(
  coeffectwt,
  index = str_c(
    str_remove_all(coeffectwt[[1]], "\\D"),
    str_remove_all(coeffectwt[[2]], "\\D"),
    sep = "-"
  )
)

Epistasis <- coeffectmut %>%
  left_join(coeffectwt %>% transmute(index, cowt = .[[3]]), by = "index")

colnames(Epistasis) = c("element 1", "element 2", "coeffectmut", "index", "coeffectwt")
Epistasis <- mutate(Epistasis, epistasis =  log2(Epistasis$coeffectmut/Epistasis$coeffectwt))

write_xlsx(Epistasis, "D:/xxx/SR3 epistasis.xlsx")
write_xlsx(coeffectwt,"D:/xxx/R9-2 wt coeffect.xlsx")

