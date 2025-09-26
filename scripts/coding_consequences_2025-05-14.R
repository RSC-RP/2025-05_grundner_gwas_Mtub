# See association_all_pe_ppe_2025-05-14.qmd
library(VariantAnnotation)
library(GenomicRanges)
library(Biostrings)

setwd("/data/hps/assoc/private/grundner_lab/user/lclar5/2024-08_grundner_gwas/workbooks")

source("../scripts/translation_functions.R")

fasta <- readDNAStringSet("../../2024-08_grundner_gatk/resources/MT_H37RV_V3.fasta") 

geneGR <- readRDS("../results/R_objects/gene_locations_2025-05-14.rds")

ngene <- length(geneGR)
GT_aa_list <- vector(mode = "list", length = ngene)
vardf_list <- vector(mode = "list", length = ngene)
aadf_list <- vector(mode = "list", length = ngene)

for(i in seq_len(ngene)){
  message(paste(i, names(geneGR)[i], geneGR$Locus[i]))
  
  thisaa <- translate(fasta[geneGR[i]])[[1]]
  
  thisvcf <- readVcf("../results/vcf/Mtub_3datasets_173genes.vcf.gz",
                     param = ScanVcfParam(geno = "GT", which = geneGR[i]))
  nvar <- nrow(thisvcf)
  # Set up variant (nt) data frame
  vardf_list[[i]] <- data.frame(Gene = rep(names(geneGR)[i], nvar),
                                Locus = rep(geneGR$Locus[i], nvar),
                                Position = start(thisvcf),
                                Ref = as.character(rowRanges(thisvcf)$REF),
                                Alt = as.character(unlist(rowRanges(thisvcf)$ALT)))
  vardf_list[[i]]$Variant <-
    paste0(vardf_list[[i]]$Position, ":", vardf_list[[i]]$Ref, "/",
           vardf_list[[i]]$Alt)
  if(as.character(strand(geneGR[i])) == "+"){
    vardf_list[[i]]$AAposition <-
      (vardf_list[[i]]$Position - start(geneGR[i])) %/% 3L + 1L
  } else {
    vardf_list[[i]]$AAposition <-
      (end(geneGR[i]) - vardf_list[[i]]$Position) %/% 3L + 1L
  }
  # Identify indels
  vardf_list[[i]]$Type <- "substitution"
  temp1 <- nchar(vardf_list[[i]]$Alt) - nchar(vardf_list[[i]]$Ref)
  temp2 <- temp1 %% 3L
  vardf_list[[i]]$Type[temp1 > 0 & temp2 == 0] <- "inframe_ins"
  vardf_list[[i]]$Type[temp1 < 0 & temp2 == 0] <- "inframe_del"
  vardf_list[[i]]$Type[temp2 != 0] <- "frameshift"
  # Name for grouping by position and type
  vardf_list[[i]]$genepos <- paste(vardf_list[[i]]$Gene,
                                   vardf_list[[i]]$AAposition,
                                   vardf_list[[i]]$Type, sep = ":")
  
  # Set up residue (aa) data frame
  aadf_list[[i]] <- data.frame(Residue = unique(vardf_list[[i]]$genepos))
  aadf_list[[i]]$Gene <- names(geneGR)[i]
  temp <- strsplit(aadf_list[[i]]$Residue, split = ":")
  aadf_list[[i]]$Pos <- sapply(temp, \(x) as.integer(x[2]))
  aadf_list[[i]]$Type <- sapply(temp, '[', 3)
  aadf_list[[i]]$refAA <- NA_character_
  for(j in seq_len(nrow(aadf_list[[i]]))){
    if(aadf_list[[i]]$Pos[j] < 1){
      aadf_list[[i]]$refAA[j] <- "null"
    } else {
      aadf_list[[i]]$refAA[j] <-
        as.character(subseq(thisaa, start = aadf_list[[i]]$Pos[j],
                            width = 1))
    }
  }
  aadf_list[[i]]$Variants <-
    sapply(aadf_list[[i]]$Residue,
           \(x) paste(vardf_list[[i]]$Variant[vardf_list[[i]]$genepos == x],
                      collapse = ";"))
  
  # Translate each position in each sample
  vardf_list[[i]]$CodonPosition <- NA_integer_
  aadf_list[[i]]$majorAA <- NA_character_
  aadf_list[[i]]$minorAA <- NA_character_
  
  GT_aa_list[[i]] <- matrix(NA_character_, nrow = ncol(thisvcf),
                            ncol = nrow(aadf_list[[i]]),
                            dimnames = list(colnames(thisvcf), 
                                            aadf_list[[i]]$Residue))
  gr <- geneGR[i]
  for(j in seq_len(nrow(aadf_list[[i]]))){
    res <- aadf_list[[i]]$Residue[j]
    pos <- aadf_list[[i]]$Pos[j]
    gtrows <- which(vardf_list[[i]]$genepos == res)
    
    if(as.character(strand(gr)) == '+'){
      codon <- GRanges(seqnames = seqnames(gr),
                       IRanges(start = start(gr) + (pos - 1L) * 3L,
                               width = 3L),
                       strand = '+')
      vardf_list[[i]]$CodonPosition[gtrows] <-
        vardf_list[[i]]$Pos[gtrows] - start(codon) + 1L
      alts <- DNAStringSet(vardf_list[[i]]$Alt[gtrows])
      refs <- DNAStringSet(vardf_list[[i]]$Ref[gtrows])
    } else {
      codon <- GRanges(seqnames = seqnames(gr),
                       IRanges(end = end(gr) - (pos - 1L) * 3L,
                               width = 3L),
                       strand = '-')
      vardf_list[[i]]$CodonPosition[gtrows] <-
        end(codon) - vardf_list[[i]]$Pos[gtrows] + 1L
      alts <- reverseComplement(DNAStringSet(vardf_list[[i]]$Alt[gtrows]))
      refs <- reverseComplement(DNAStringSet(vardf_list[[i]]$Ref[gtrows]))
    }
    
    thisgeno <- t(geno(thisvcf)$GT[gtrows,,drop=FALSE])
    suppressWarnings(mode(thisgeno) <- "integer")
    # Translate and add to matrix
    if(aadf_list[[i]]$Type[j] == "inframe_del"){
      maxdiff <- max(width(refs) - width(alts))
      codon <- resize(codon, width = maxdiff + 3L, fix = "start")
    }
    if(aadf_list[[i]]$Type[j] %in% c("substitution", "inframe_ins", "inframe_del")){
      codonseq <- fasta[codon]
      GT_aa_list[[i]][,res] <-
        translate_substitutions(pos, vardf_list[[i]]$CodonPosition[gtrows],
                                gr, thisgeno, codonseq, alts, refs)
    }
    if(aadf_list[[i]]$Type[j] == "frameshift"){
      GT_aa_list[[i]][,res] <- translate_frameshifts(aadf_list[[i]]$refAA[j],
                                                     thisgeno)
    }
    
    # Add info to residue table
    tab <- sort(table(GT_aa_list[[i]][,res]), decreasing = TRUE)
    aadf_list[[i]]$majorAA[j] <- names(tab)[1]
    aadf_list[[i]]$minorAA[j] <- paste(names(tab)[-1], collapse = ";")
  }
  
  # Check - are there any frameshifts that would cancel each other out?
  temp <- cancel_frameshifts(vardf_list[[i]], aadf_list[[i]],
                             geno(thisvcf)$GT, GT_aa_list[[i]],
                             gr, fasta)
  aadf_list[[i]] <- temp[[1]]
  GT_aa_list[[i]] <- temp[[2]]
  
  # filter synonymous positions
  keep <- which(aadf_list[[i]]$minorAA != "")
  aadf_list[[i]] <- aadf_list[[i]][keep,]
  GT_aa_list[[i]] <- GT_aa_list[[i]][,keep,drop=FALSE]
}

save(GT_aa_list, vardf_list, aadf_list,
     file = paste0("../results/R_objects/genotype_by_residue_", Sys.Date(), ".RData"))
