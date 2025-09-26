# make heatmap of relatedness

setwd("/data/hps/assoc/private/grundner_lab/user/lclar5/2024-08_grundner_gwas/results")

GRM <- readRDS("R_objects/relatedness_rand10_2024-12-10.rds")

GRM[GRM < 0] <- 0

samdf <- data.frame(row.names = rownames(GRM))
samdf$Dataset <- "Orig3k"
samdf$Dataset[startsWith(rownames(samdf), "TBportal_")] <- "TBportal"
samdf$Dataset[startsWith(rownames(samdf), "CRyPTIC_")] <- "CRyPTIC"

sidecols <- c(Orig3k = "blue", CRyPTIC = "red", 
              TBportal = "darkgreen")[samdf$Dataset]

tiff("figures/relatedness_heatmap_2024-12-12.tiff",
     compression = "lzw", res = 200,
     height = 1800, width = 1800)
heatmap(GRM, symm = TRUE, RowSideColors = sidecols,
        ColSideColors = sidecols, labRow = "", labCol = "")
dev.off()

