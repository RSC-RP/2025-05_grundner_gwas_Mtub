# Run MDS on relatedness

setwd("/data/hps/assoc/private/grundner_lab/user/lclar5/2024-08_grundner_gwas/results/R_objects")

GRM <- readRDS("relatedness_rand10_2024-12-10.rds")

GRM[GRM < 0] <- 0

mymds <- cmdscale(GRM)

saveRDS(mymds, file = "MDS_rand10_2024-12-12.rds")
