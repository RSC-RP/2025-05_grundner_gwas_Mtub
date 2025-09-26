library(Rsubread)
library(GenomicRanges)

# see notes in association_all_pe_ppe_2025-05-14.qmd
# Getting read counts in genes to demonstrate that certain genes are sequenced
# more poorly than others.

setwd("/data/hps/assoc/private/grundner_lab/user/lclar5/2024-08_grundner_gwas")

# 2238 instead of 2699 for some reason
bamfiles <- list.files("../2024-08_grundner_gatk/results/bwa_orig3k",
                       ".*\\.bam$", full.names = TRUE)

gff <- rtracklayer::import("data/Mycobacterium_tuberculosis_H37Rv_gff_v5.gff")

gff_cds <- gff[gff$type == "CDS"]

saf_cds <- data.frame(GeneID = gff_cds$Locus,
                      Chr = seqnames(gff_cds),
                      start = start(gff_cds),
                      end = end(gff_cds),
                      strand = strand(gff_cds))
saf_cds$Chr <- "MT_H37RV_V3"

tblist <- featureCounts(bamfiles,
                        annot.ext = saf_cds,
                        strandSpecific = 0L,
                        isPairedEnd = TRUE,
                        nthreads = 16L)

saveRDS(tblist, file = "results/R_objects/featurecounts_orig3k_2025-05-22.rds")
