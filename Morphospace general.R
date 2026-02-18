### 1. Packages
library(Morpho)
library(geomorph)
library(ape)
library(paleotree)
library(readxl)
library(scatterplot3d)

### 2. Set working directory
setwd('/Users/aldombp/Library/CloudStorage/GoogleDrive-aldomar1955@gmail.com/My Drive/Scaphokogia huachafo/Datasets/CFA analyses (final version)/Whole Dataset')

### 3. Import PTS landmarks (including semi-landmarks)
import.pts <- function(Landmark) {
  wd <- getwd()
  ptslist <<- dir(path = wd, pattern = ".pts")
  ptsarray <<- array(dim=c(Landmark,3,length(ptslist)))
  for(i in 1:length(ptslist)) {
    ptsarray[,,i] <<- as.matrix(read.table(file=ptslist[i], skip=2, header=F, sep="", row.names=1))
  }
  dimnames(ptsarray)[[3]] <<- substr(ptslist,1,nchar(ptslist)-4)
  dimnames(ptsarray)[[1]] <<- read.table(file=ptslist[1], skip=2, header=F, sep="")[,1]
}

import.pts(Landmark=37)  # 37 = total landmarks including semilandmarks
array.lm <- ptsarray

### 4. Correct curves for gpagen based on your 37 landmarks PTS file
# Type 1 landmarks: 1–7
# C000: 8–22, C001: 23–37
# For gpagen, semi-landmark curves need a 3-column matrix: start, middle, end
curves <- rbind(
  cbind(8:20, 9:21, 10:22),    # C000
  cbind(23:35, 24:36, 25:37)   # C001
)


### 5. GPA (Generalized Procrustes Analysis) with sliding semi-landmarks
ps <- gpagen(array.lm, curves = curves, ProcD = TRUE)

### 6. Load phylogeny
tree <- read.nexus("Tree.txt", tree.names = NULL, force.multi = FALSE)
plot(tree)  # optional quick check

### 7. Lets get data from the tree to calibrate

ages <- read_excel("Data.xlsx", col_names = TRUE)

ages$FAD <- as.numeric(ages$FAD)
ages$LAD <- as.numeric(ages$LAD)
ages$ID  <- trimws(as.character(ages$ID))

ages$FAD[is.na(ages$FAD)] <- 0
ages$LAD[is.na(ages$LAD)] <- 0

### Prepare time matrix
time_matrix <- as.matrix(ages[, c("FAD", "LAD")])
rownames(time_matrix) <- ages$ID

### Read tree and clean labels
tree <- read.nexus("Tree.txt")
tree$tip.label <- trimws(tree$tip.label)

### Force exact label match
common <- intersect(tree$tip.label, rownames(time_matrix))
tree <- drop.tip(tree, setdiff(tree$tip.label, common))
time_matrix <- time_matrix[common, ]

### Fix zero-length branches
tree$edge.length <- rep(1e-6, nrow(tree$edge))

### 8. Time-calibrate
tree_time <- timePaleoPhy(
  tree,
  timeData = time_matrix,
  type = "equal",
  vartime = 1
)

### Check
plot(tree_time, cex=0.7)

### 9. Classical PCA (PaCA) with phylogeny
PaCA <- gm.prcomp(ps$coords, phy = tree_time)
summary(PaCA)

### 10. Plot morphospace with phylogeny (phylomorphospace)
plot(PaCA, phylo = TRUE)

### 11. Run phylogenetic PCA (GLS-based) using geomorph
phy_pca <- gm.prcomp(
  ps$coords,
  phy = tree_time,   # calibrated tree
  GLS = TRUE
)

# Summary
summary(phy_pca)

# Plot
plot(phy_pca, phylo = TRUE)


# 12. Statistical support for phylogenetic signal in morphospace
PS_test <- physignal(A = ps$coords, phy = tree_time, iter = 999)
summary(PS_test)



# 13. Statistical support for phylogenetic signal in phyloPCA
## grouping variable = "General ID"
group <- factor(ages$`General ID`)
names(group) <- ages$ID   # taxa/specimen IDs that match ps$coords and tree tip labels

## match to shape order
group <- group[dimnames(ps$coords)[[3]]]

## drop missing groups and prune everything to match
keep  <- !is.na(group)
group <- droplevels(group[keep])
shape <- ps$coords[, , keep]

tree2 <- drop.tip(tree_time, setdiff(tree_time$tip.label, names(group)))

## align ordering exactly (recommended)
shape <- shape[, , tree2$tip.label]
group <- group[tree2$tip.label]

## phylogenetic MANOVA (Procrustes GLS)
phy_manova <- procD.pgls(
  shape ~ group,
  phy  = tree2,
  iter = 999
)

summary(phy_manova)


