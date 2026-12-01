## load required packages
library(nlme)
library(geomorph)
library(geiger)
library(phytools)
library(diversitree)
library(car)
library(MASS)
library(randomForest)
library(caret)


## read in the landmark data
snake_lms <- readmulti.nts(list.files(pattern = ".nts"))
# remove suffixes for phylogenetic analysis
dimnames(snake_lms)[3][[1]] <- sub("\\..*", "", dimnames(snake_lms)[3][[1]])


## subset landmarks by module

# "non-trophic" module (braincase, postorbitals, prefrontals, nasals and premaxilla)
notr_lms <- snake_lms[c(1:8, 15:47),,]

# mandible (excludes specimen with missing data)
mand_lms <- snake_lms[67:73,,-28]

# maxilla
maxi_lms <- snake_lms[9:14,,]

# supratemporal (excludes specimen with no supratemporal)
supr_lms <- snake_lms[48:51,,-c(28, 34, 128)]

# quadrate
quad_lms <- snake_lms[52:54,,]

# pterygoid
pter_lms <- snake_lms[55:59,,]

# palatine
pala_lms <- snake_lms[60:63,,]

# ectopterygoid
ecto_lms <- snake_lms[64:66,,]


## procrustes analysis (excludes specimen missing data for supratemporal)

# analysis
GPA_notr <- gpagen(notr_lms)
GPA_mand <- gpagen(mand_lms)
GPA_maxi <- gpagen(maxi_lms)
GPA_quad <- gpagen(quad_lms)
GPA_pter <- gpagen(pter_lms)
GPA_pala <- gpagen(pala_lms)
GPA_ecto <- gpagen(ecto_lms)
GPA_supr <- gpagen(supr_lms)

# extract aligned coordinates
aligned_notr <- GPA_notr$coords
aligned_mand <- GPA_mand$coords
aligned_maxi <- GPA_maxi$coords
aligned_quad <- GPA_quad$coords
aligned_pter <- GPA_pter$coords
aligned_pala <- GPA_pala$coords
aligned_ecto <- GPA_ecto$coords
aligned_supr <- GPA_supr$coords

## read in all phylogenetic data
phylo_labels <- scan(file="phylo_labels", what="character")

# remove species with missing supratemporal
phylo_labels_supr <- phylo_labels[-match("Sibynomorphus_turgidus", phylo_labels)]

# extract aligned coordinates again with phylogenetic data
aligned_notr_phylo <- aligned_notr[,,phylo_labels]
aligned_mand_phylo <- aligned_mand[,,phylo_labels]
aligned_maxi_phylo <- aligned_maxi[,,phylo_labels]
aligned_quad_phylo <- aligned_quad[,,phylo_labels]
aligned_pter_phylo <- aligned_pter[,,phylo_labels]
aligned_pala_phylo <- aligned_pala[,,phylo_labels]
aligned_ecto_phylo <- aligned_ecto[,,phylo_labels]
aligned_supr_phylo <- aligned_supr[,,phylo_labels_supr]

# read in 148 species tree
Zaher_tree <- read.tree("Zaher_2019_Phylogeny_SpeciesLandmarked.tre")

# tree for supratemporal dataset
Zaher_tree_supr <- keep.tip(Zaher_tree, phylo_labels_supr)

## read in the ecological data
eco_data <- read.csv("Ecological_Data.csv", row.names=1)

# ecological data for supratemporal exception
eco_data_supr <- eco_data[phylo_labels_supr, ]


## principal component analyses
PCA_raw_notr <- gm.prcomp(aligned_notr_phylo)
comps_raw_notr <- PCA_raw_notr$x
PCA_raw_mand <- gm.prcomp(aligned_mand_phylo)
comps_raw_mand <- PCA_raw_mand$x
PCA_raw_maxi <- gm.prcomp(aligned_maxi_phylo)
comps_raw_maxi <- PCA_raw_maxi$x
PCA_raw_quad <- gm.prcomp(aligned_quad_phylo)
comps_raw_quad <- PCA_raw_quad$x
PCA_raw_pter <- gm.prcomp(aligned_pter_phylo)
comps_raw_pter <- PCA_raw_pter$x
PCA_raw_pala <- gm.prcomp(aligned_pala_phylo)
comps_raw_pala <- PCA_raw_pala$x
PCA_raw_ecto <- gm.prcomp(aligned_ecto_phylo)
comps_raw_ecto <- PCA_raw_ecto$x
PCA_raw_supr <- gm.prcomp(aligned_supr_phylo)
comps_raw_supr <- PCA_raw_supr$x


## create data frame for each module
df_notr <- data.frame(coords=comps_raw_notr, Habitat_Use=eco_data[,1], Diet=eco_data[,2], c_size=GPA_notr$Csize[phylo_labels])
df_notr <- df_notr[match(Zaher_tree$tip.label, row.names(df_notr)),]
df_mand <- data.frame(coords=comps_raw_mand, Habitat_Use=eco_data[,1], Diet=eco_data[,2], c_size=GPA_mand$Csize[phylo_labels])
df_mand <- df_mand[match(Zaher_tree$tip.label, row.names(df_mand)),]
df_maxi <- data.frame(coords=comps_raw_maxi, Habitat_Use=eco_data[,1], Diet=eco_data[,2], c_size=GPA_maxi$Csize[phylo_labels])
df_maxi <-df_maxi[match(Zaher_tree$tip.label, row.names(df_maxi)),]
df_quad <- data.frame(coords=comps_raw_quad, Habitat_Use=eco_data[,1], Diet=eco_data[,2], c_size=GPA_quad$Csize[phylo_labels])
df_quad <-df_quad[match(Zaher_tree$tip.label, row.names(df_quad)),]
df_pter <- data.frame(coords=comps_raw_pter, Habitat_Use=eco_data[,1], Diet=eco_data[,2], c_size=GPA_pter$Csize[phylo_labels])
df_pter <-df_pter[match(Zaher_tree$tip.label, row.names(df_pter)),]
df_pala <- data.frame(coords=comps_raw_pala, Habitat_Use=eco_data[,1], Diet=eco_data[,2], c_size=GPA_pala$Csize[phylo_labels])
df_pala <-df_pala[match(Zaher_tree$tip.label, row.names(df_pala)),]
df_ecto <- data.frame(coords=comps_raw_ecto, Habitat_Use=eco_data[,1], Diet=eco_data[,2], c_size=GPA_ecto$Csize[phylo_labels])
df_ecto <-df_ecto[match(Zaher_tree$tip.label, row.names(df_ecto)),]
df_supr <- data.frame(coords=comps_raw_supr, Habitat_Use=eco_data_supr[,1], Diet=eco_data_supr[,2], c_size=GPA_supr$Csize[phylo_labels_supr])
df_supr <-df_supr[match(Zaher_tree_supr$tip.label, row.names(df_supr)),]


## test for effect of ecological variables and size on PC variation

# PC1
Anova(gls(coords.Comp1 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_notr, method = "ML"), type = "III") # habitat use and size are significant predictors
Anova(gls(coords.Comp1 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_mand, method = "ML"), type = "III") # habitat use and size are significant predictors
Anova(gls(coords.Comp1 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_maxi, method = "ML"), type = "III") # habitat use and diet are significant predictors
Anova(gls(coords.Comp1 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_quad, method = "ML"), type = "III") # ecological predictors insignificant
Anova(gls(coords.Comp1 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_pter, method = "ML"), type = "III") # habitat use and diet are significant predictors
Anova(gls(coords.Comp1 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_pala, method = "ML"), type = "III") # ecological predictors insignificant
Anova(gls(coords.Comp1 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_ecto, method = "ML"), type = "III") # habitat use is significant predictor
Anova(gls(coords.Comp1 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_supr, method = "ML"), type = "III") # ecological predictors insignificant

# PC2
Anova(gls(coords.Comp2 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_notr, method = "ML"), type = "III") # habitat use and diet are significant predictors
Anova(gls(coords.Comp2 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_mand, method = "ML"), type = "III") # habitat use and size are significant predictors
Anova(gls(coords.Comp2 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_maxi, method = "ML"), type = "III") # habitat use and diet are significant predictors
Anova(gls(coords.Comp2 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_quad, method = "ML"), type = "III") # habitat use and size are significant predictors
Anova(gls(coords.Comp2 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_pter, method = "ML"), type = "III") # habitat use is significant predictor
Anova(gls(coords.Comp2 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_pala, method = "ML"), type = "III") # habitat use, diet, and size are significant predictors
Anova(gls(coords.Comp2 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_ecto, method = "ML"), type = "III") # habitat use and diet are significant predictors
Anova(gls(coords.Comp2 ~ Habitat_Use+Diet+log(c_size), correlation = corBrownian(phy = Zaher_tree), data = df_supr, method = "ML"), type = "III") # ecological predictors insignificant

# maxilla selected due to significance of ecological predictors for PC1 and PC2


## allometric (size-based shape variation) analysis for size-influenced modules

## create data frame
gdf_maxi <- geomorph.data.frame(coords=aligned_maxi_phylo, Habitat_Use=eco_data[,1], Diet=eco_data[,2], c_size=GPA_maxi$Csize[phylo_labels], phy = Zaher_tree)

# regression with size as a predictor of shape
size_lr_maxi <- procD.lm(coords ~ log(c_size), data = gdf_maxi)

# create array containing residual values for size
size_eff_maxi <- arrayspecs(size_lr_maxi$residuals, p=dim(aligned_maxi_phylo)[1], k=dim(aligned_maxi_phylo)[2])

# create array with size-free landmark coordinates 
size_adj_maxi <- size_eff_maxi + array(aligned_maxi_phylo, dim(size_eff_maxi))

# create size-free principal components
PCA_sf_maxi <- gm.prcomp(size_adj_maxi)

  
## linear discriminant analysis

# create data frame of ecological variables and PCs
class_df <- data.frame(species = row.names(df_maxi), raw_pc1 = as.numeric(as.vector(PCA_raw_maxi$x[,1])), raw_pc2 = as.numeric(as.vector(PCA_raw_maxi$x[,2])), sf_pc1 = as.numeric(as.vector(PCA_sf_maxi$x[,1])), sf_pc2 = as.numeric(as.vector(PCA_sf_maxi$x[,2])), Habitat_Use=eco_data[,1], Diet=eco_data[,2])

# create 70%/20%/10% (training/validation/test) subsets
set.seed(5340)
train_dat <- sample(nrow(class_df), 0.7*nrow(class_df), replace=FALSE)
train_set <- class_df[train_dat,]
valid_dat <- sample(nrow(class_df[-train_dat,]), (2/3)*nrow(class_df[-train_dat,]))
valid_set <- class_df[valid_dat,]
rem_set <- class_df[-train_dat,]
test_set <- rem_set[-valid_dat,]
test_dat <- as.numeric(row.names(test_set))


# raw PC LDA
# training and validation
train_lda <- lda(Habitat_Use ~ raw_pc1 + raw_pc2, data = train_set)
pred_148 <- train_lda%>%predict(valid_set)
post_148 <- head(pred_148$posterior, 30)

# testing on held-out data
test_148 <- train_lda%>%predict(test_set)
test_post_148 <- head(test_148$posterior, 15)
tab_148 <- table(test_148$class, test_set$Habitat_Use)

# size-free PC LDA
sf_train_lda <- lda(Habitat_Use ~ sf_pc1 + sf_pc2, data = train_set)
sf_pred_148 <- sf_train_lda%>%predict(valid_set)
sf_post_148 <- head(sf_pred_148$posterior, 30)

# testing on held-out data
sf_test_148 <- sf_train_lda%>%predict(test_set)
sf_test_post_148 <- head(sf_test_148$posterior, 15)
sf_tab_148 <- table(sf_test_148$class, test_set$Habitat_Use)

# sample size tests
# 100 species
class_df_100 <- sample(nrow(class_df), 100, replace=FALSE)
class_df_100 <- class_df[class_df_100,]
train_dat_100 <- sample(nrow(class_df_100), 0.7*nrow(class_df_100), replace=FALSE)
train_set_100 <- class_df_100[train_dat_100,]
valid_dat_100 <- sample(nrow(class_df_100[-train_dat_100,]), (2/3)*nrow(class_df_100[-train_dat_100,]))
valid_set_100 <- class_df_100[valid_dat_100,]
rem_set_100 <- class_df_100[-train_dat_100,]
test_set_100 <- rem_set_100[-valid_dat_100,]
test_dat_100 <- as.numeric(row.names(test_set_100))

train_lda_100 <- lda(Habitat_Use ~ raw_pc1 + raw_pc2, data = train_set_100)
pred_148_100 <- train_lda_100%>%predict(valid_set_100)
post_148_100 <- head(pred_148_100$posterior, 30)

test_100 <- train_lda_100%>%predict(test_set_100)
test_post_100 <- head(test_100$posterior, 15)
tab_100 <- table(test_100$class, test_set_100$Habitat_Use)

# 124 species
class_df_124 <- sample(nrow(class_df), 124, replace=FALSE)
class_df_124 <- class_df[class_df_124,]
train_dat_124 <- sample(nrow(class_df_124), 0.7*nrow(class_df_124), replace=FALSE)
train_set_124 <- class_df_124[train_dat_124,]
valid_dat_124 <- sample(nrow(class_df_124[-train_dat_124,]), (2/3)*nrow(class_df_124[-train_dat_124,]))
valid_set_124 <- class_df_124[valid_dat_124,]
rem_set_124 <- class_df_124[-train_dat_124,]
test_set_124 <- rem_set_124[-valid_dat_124,]
test_dat_124 <- as.numeric(row.names(test_set_124))

train_lda_124 <- lda(Habitat_Use ~ raw_pc1 + raw_pc2, data = train_set_124)
pred_148_124 <- train_lda_124%>%predict(valid_set_124)
post_148_124 <- head(pred_148_124$posterior, 30)

test_124 <- train_lda_124%>%predict(test_set_124)
test_post_124 <- head(test_124$posterior, 15)
tab_124 <- table(list(predicted = test_124$class, observed = test_set_124$Habitat_Use))


## random forest

# raw PC RF
# training and validation
modelrf <- randomForest(factor(Habitat_Use) ~ raw_pc1 + raw_pc2, ntree=1000,
                      mtry = 1, data = train_set, importance = TRUE)
modelrf
predrf <- predict(modelrf, newdata = valid_set)
table(predrf, valid_set$Habitat_Use)

# testing on held-out data
predrf2 <- predict(modelrf, newdata = test_set)
table(predrf2, test_set$Habitat_Use)

# size-free PC RF
# training and validation
sf_modelrf <- randomForest(factor(Habitat_Use) ~ sf_pc1 + sf_pc2, ntree=1000,
                        mtry = 1, data = train_set, importance = TRUE)
sf_modelrf
sf_predrf <- predict(sf_modelrf, newdata = valid_set)
table(sf_predrf, valid_set$Habitat_Use)

# testing on held-out data
sf_predrf2 <- predict(sf_modelrf, newdata = test_set)
table(sf_predrf2, test_set$Habitat_Use)

# sample size tests

# 100 species
modelrf_100 <- randomForest(factor(Habitat_Use) ~ raw_pc1 + raw_pc2, ntree=1000,
                        mtry = 1, data = train_set_100, importance = TRUE)
modelrf_100
predrf_100 <- predict(modelrf_100, newdata = valid_set_100)
table(predrf_100, valid_set_100$Habitat_Use)

predrf2_100 <- predict(modelrf_100, newdata = test_set_100)
table(predrf2_100, test_set_100$Habitat_Use)

# 124 species
modelrf_124 <- randomForest(factor(Habitat_Use) ~ raw_pc1 + raw_pc2, ntree=1000,
                            mtry = 1, data = train_set_124, importance = TRUE)
modelrf_124
predrf_124 <- predict(modelrf_124, newdata = valid_set_124)
table(predrf_124, valid_set_124$Habitat_Use)

predrf2_124 <- predict(modelrf_124, newdata = test_set_124)
table(predrf2_124, test_set_124$Habitat_Use)

