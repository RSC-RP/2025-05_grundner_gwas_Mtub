# Run do hierarchical clustering on relatedness

setwd("/data/hps/assoc/private/grundner_lab/user/lclar5/2024-08_grundner_gwas/results/R_objects")

GRM <- readRDS("relatedness_rand10_2024-12-10.rds")

GRM[GRM < 0] <- 0

mytree <- hclust(dist(GRM))

saveRDS(mytree, file = "hclust_rand10_2024-12-13.rds")
