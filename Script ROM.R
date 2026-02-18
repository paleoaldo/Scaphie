#### ROM (Range of Atlanto-Occipital Movement) analysis dataset based on:
## Okamura, T., & Fujiwara, S. I. (2020). The range of atlanto‐occipital joint motion in cetaceans reflects their feeding behavior. Journal of Anatomy, 236(3), 434-447.

setwd('/Users/aldombp/Library/CloudStorage/GoogleDrive-aldomar1955@gmail.com/My Drive/Scaphokogia huachafo/Datasets/ROM')
library(ggplot2)
library(readxl)
Data<- read_excel("Dataset AtlantOccip.xlsx")
View(Data)
ggplot(Data, aes(x=MaxD, y=MaxV, color=Capture, shape=Prey))+geom_point()

