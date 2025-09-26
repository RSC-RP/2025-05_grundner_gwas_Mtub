# Estimate relatedness when there is missing data.
# See vcf_filter_2024-12-6.qmd

setwd("/data/hps/assoc/private/grundner_lab/user/lclar5/2024-08_grundner_gwas/results/R_objects")

GTfilt <- readRDS("GTfilt_rand10_2024-12-10.rds")

gt_centered <- scale(t(GTfilt), center = TRUE, scale = FALSE)

G <- matrix(NA_real_, nrow = nrow(gt_centered), ncol = nrow(gt_centered),
            dimnames = list(rownames(gt_centered), rownames(gt_centered)))

m <- 0L

for(i in 1:nrow(gt_centered)){
  for(j in i:nrow(gt_centered)){
    G[i,j] <- G[j,i] <- mean(gt_centered[i,] * gt_centered[j,], na.rm = TRUE)
    m <- m + 1L
    if(m %% 50000L == 0L){
      message(paste0("Row ", i, " col ", j))
    }
  }
}

saveRDS(G, "relatedness_rand10_2024-12-10.rds")
