# Make a file for the revised variant calling pipeline so that it can make a
# VCF with just the genes of interest.

genedf <- read.csv("data/Kinase.and.Control.Genes.of.Interest.csv")

genechr <- paste0(genedf$SEQ_ID, ":", genedf$POSITION, "-", genedf$END)

# add in ppe3, pe25, ppe41, ppe42
# Pe25 (Rv2431c) 2727967-2728266
# Ppe41 (Rv2430c) 2727336-2727920
# Ppe42 (Rv2608) 2935046-2936788


genechr <- c(genechr[1:4], "MT_H37RV_V3:339364-340974", genechr[5:15],
             "MT_H37RV_V3:2727336-2727920", "MT_H37RV_V3:2727967-2728266",
             "MT_H37RV_V3:2935046-2936788", genechr[16:17])

write.table(data.frame(V1 = seq_along(genechr) - 1,
                       V2 = genechr),
            file = "../2024-08_grundner_gatk/data/goi_regions.txt",
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

# Write a file with all regions

gensize = 4411532L
chunksize = 10000L

allstarts <- seq(1, (gensize %/% chunksize) * chunksize + 1L, by = chunksize)
allends <- seq(chunksize, (gensize %/% chunksize) * chunksize, by = chunksize)
allends <- c(allends, gensize)

allchr <- paste0("MT_H37RV_V3:", allstarts, "-", allends)

write.table(data.frame(V1 = seq_along(allchr) - 1,
                       V2 = allchr),
            file = "../2024-08_grundner_gatk/data/all_regions.txt",
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
