library(tibble)
library(tidyr)
library(stringr)
library(dplyr)
library(ggplot2)
library(tidyverse)
library(writexl)
library(readxl)
#mut wt list
wt<- as.character(read.table("wt list.csv")[,2]) 
allmut2 <- as.character(read.table("mutation list.csv")[,2])
allmut <- paste(rep(c(1:116), each = length(c("A", "G", "C", "T"))), c("A", "G", "C", "T"), sep = "")
l2 <- length(allmut2)

#round 0 wt freq
sinfreq0 <- read.csv("D:/xxx/R0 single frequency.csv")[,3:466]
colnames(sinfreq0) <- allmut
wt0freq <- sinfreq0[,wt]

#round final wt freq / r0 (std)
sinfreq <- read.csv("D:/xxx/SR3 single frequency.csv")[,3:466]
colnames(sinfreq) <- allmut

wt9freq <- sinfreq[,wt]
stdwt9freq <- as.data.frame(NULL)
stdwt9freq [1:116,1] <- wt
stdwt9freq[1:116,2] <- as.numeric(wt9freq[2,1:116]) /as.numeric(wt0freq[2,1:116])
colnames(stdwt9freq) <- c("positions","freqency")

#round final wt co frequency
stdwtcofreq <- read.csv("D:/xxx/SR3 wt std cofreqency.csv")[,2:116]
row.names(stdwtcofreq) <- wt
colnames(stdwtcofreq) <- wt[-1]

#round final wt co effect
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
write.csv(wtstdcoeffect, "SR3 wt std coeffects.csv")
#long data
coeffectwt <- mutate(wtstdcoeffect, element1 = wt, .before = 1)
coeffectwt <- pivot_longer(coeffectwt, cols = 2:116, names_to = "element2", values_to = "effects")
coeffectwt <- drop_na(coeffectwt)

#mut co effect
stdcoeffect <-read.csv("D:/xxx/SR3 std covariation effects.csv")[,2:348]
colnames(stdcoeffect) <- allmut2[-1]
rownames(stdcoeffect) <- allmut2

coeffectmut <- mutate(stdcoeffect, element1 = allmut2, .before = 1)
coeffectmut <- pivot_longer(coeffectmut, cols = 2:all_of(l2), names_to = "element2", values_to = "effects")
coeffectmut <- drop_na(coeffectmut)

#Epiatasis
Epistasis <- cbind(coeffectmut, rep(coeffectwt$effects, each = 3))
colnames(Epistasis) = c("element 1", "element 2", "coeffectmut", "coeffectwt")
Epistasis <- mutate(Epistasis, epistasis =log2(Epistasis$coeffectmut/Epistasis$coeffectwt))
write.csv(Epistasis, "D:/xxx/SR3 epistasis.csv")

#PLOTING
Epi<- read.csv("D:/xxx/R9-2 epistasis.csv")[,2:6]
colnames(Epi) = c("element1", "element2", "coeffectmut", "coeffectwt", "epistasis")
allmut2 <- as.character(read.table("mutation list.csv")[,2])

#PLOT
max(Epi$epistasis)
min(Epi$epistasis)
#factor(element1, allmut) lead to axis in the order in the allmut list
Epi$label1 <- gsub("[^[:digit:]]", "", Epi$element1)
Epi$label2 <- gsub("[^[:digit:]]", "", Epi$element2)



label_map_x <- unique(Epi[, c("element1", "label1")])  #Make label maps: list element 1 vs label 1 only once (remove repeated element 2)
label_map_y <- unique(Epi[, c("element2", "label2")])  #Make label maps: list element 2 vs label 2 only once (remove repeated element 1)
x_breaks <- allmut2[seq(1, length(allmut2), 15)]        #set break point, show every 3(1A, 1C, 1T as "1") x 5 (1, 6, 11..) labels 
y_breaks <- rev(allmut2[seq(1, length(allmut2), 15)])
x_labels <- setNames(label_map_x$label1[match(x_breaks, label_map_x$element1)], x_breaks) #Subset labels to match the breaks
y_labels <- setNames(label_map_y$label2[match(y_breaks, label_map_y$element2)], y_breaks) #Subset labels to match the breaks
y_labels["1A"] <- "1"

ggplot(Epi, aes(x = factor(element1, allmut2), y = factor(element2, allmut2), fill = epistasis))+
  geom_tile() +
  scale_fill_gradient2(low = "#081D58", mid = "white", high = "#E9687A", midpoint = 0)+
  theme(panel.background = element_blank(), panel.grid = element_blank(), axis.text.x = element_text(angle = 90),
        axis.title.x = element_blank(),
        axis.title.y = element_blank())+
  scale_y_discrete(limits = rev(allmut2), 
                   breaks = y_breaks,
                   labels = y_labels) +
  scale_x_discrete(
    breaks = x_breaks,
    labels = x_labels) +
  coord_fixed()

