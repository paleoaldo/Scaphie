### 1. Packages
library(geomorph)
library(scatterplot3d)

### 2. Import landmarks
pts_files <- list.files(pattern="\\.pts$")
n_lm <- 37
n_spec <- length(pts_files)
coords <- array(NA, dim=c(n_lm,3,n_spec),
                dimnames=list(NULL, c("X","Y","Z"), gsub("\\.pts","",pts_files)))
for(i in 1:n_spec){
  tmp <- read.table(pts_files[i], skip=2, header=F, sep="")
  coords[,,i] <- as.matrix(tmp[,2:4])
}

### 3. Define semi-landmark curves
curves <- rbind(
  cbind(8:20,9:21,10:22),   # C000
  cbind(23:35,24:36,25:37)  # C001
)

### 4. GPA with sliding semi-landmarks
ps <- gpagen(coords, curves=curves, ProcD=TRUE)

### 5. Reverse C001 order to match L-R
idx_C000 <- 8:22
idx_C001 <- 23:37
ps$coords[idx_C001,,] <- ps$coords[rev(idx_C001),,]

### 6. Define paired L-R landmarks
paired_lm <- lapply(1:length(idx_C000), function(i) c(idx_C000[i], idx_C001[i]))

### 6b. Add paired Type I landmarks
paired_type1 <- list(
  c(1,7),
  c(2,6),
  c(3,5)
)

paired_lm <- c(paired_lm, paired_type1)

### Append to existing pairs
paired_lm <- c(paired_lm, paired_type1)


### 7. Compute L-R differences (keep 3D array)
n_pairs <- length(paired_lm)
diff_array <- array(NA, dim=c(n_pairs,3,n_spec))
for(s in 1:n_spec){
  for(i in 1:n_pairs){
    diff_array[i,,s] <- ps$coords[paired_lm[[i]][1],,s] - ps$coords[paired_lm[[i]][2],,s]
  }
}

### 8. PCA directly on 3D array using gm.prcomp
pca_asym <- gm.prcomp(diff_array)

### 9. Plot morphospace with labels
plot(pca_asym, pch=21, bg="lightblue")  # base PCA plot
text(pca_asym$x[,1], pca_asym$x[,2], labels=dimnames(coords)[[3]], pos=3, cex=0.7)

### 10. Optional: compute overall asymmetry per specimen
asymmetry_scores <- apply(diff_array,3,function(x) sqrt(sum(x^2)))
asymmetry_scores

