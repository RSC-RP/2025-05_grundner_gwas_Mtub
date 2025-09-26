# See coding_consequences_2025-05-14.R

mtchgeno <- function(thisgeno, unqgeno){
  return(match(data.frame(t(thisgeno)), data.frame(t(unqgeno))))
}

# pos = position within the peptide. Single integer
# cpos = vector, one value per nucleotide variant, of 1, 2, or 3 indicating position within codon
# gr = GenomicRanges just for this CDS (prokaryotic; one exon)
# thisgeno = nucleotide genotype matrix, binary, samples in rows and variants in columns
# codonseq = DNAStringSet for just this codon
# alts = character vector, one per variant, of alternative nucleotides 
#
# returns character vector of amino acid for each sample
translate_substitutions <- function(pos, cpos, gr, thisgeno, codonseq, alts, refs){
  stopifnot(length(alts) == ncol(thisgeno))
  stopifnot(length(cpos) == length(alts))
  # Find all unique genotypes at this codon
  unqgeno <- unique(thisgeno)
  # Match each sample back to one of the unique genotypes
  mtch <- mtchgeno(thisgeno, unqgeno)
  
  # Translate each unique genotype
  transgeno <- rep(NA_character_, nrow(unqgeno))
  for(k in seq_along(transgeno)){
    if(any(is.na(unqgeno[k,]))) next
    tempseq <- codonseq
    for(l in which(unqgeno[k,] == 1L)){
      Biostrings::subseq(tempseq, start = cpos[l], width = width(refs[l])) <- alts[l]
    }
    transgeno[k] <- 
      as.character(Biostrings::translate(tempseq, no.init.codon = pos != 1L))
  }
  return(transgeno[mtch])
}

translate_frameshifts <- function(refAA, thisgeno){
  transgeno <- rep(NA_character_, nrow(thisgeno))
  transgeno[which(rowMeans(thisgeno == 0L) == 1)] <- refAA
  transgeno[which(rowSums(thisgeno == 1L) > 0)] <- "fs"
  return(transgeno)
}

# vardf, aadf, and GT_aa are items from their respective lists
# GT_nt is geno(vcf)$GT
# This function finds frameshift mutations that cancel each other out and
# adjusts the amino acid genotype matrix.
cancel_frameshifts <- function(vardf, aadf, GT_nt, GT_aa, gr, fasta){
  fsrows <- which(vardf$Type == "frameshift" & vardf$AAposition > 0L)
  fsres <- vardf$genepos[fsrows]
  fswid <- nchar(vardf$Alt[fsrows]) - nchar(vardf$Ref[fsrows])
  thisgeno <- t(GT_nt[fsrows,])
  suppressWarnings(mode(thisgeno) <- "integer")
  unqgeno <- unique(thisgeno)
  mtch <- mtchgeno(thisgeno, unqgeno)
  
  gnstrand <- as.character(strand(gr))
  
  for(k in seq_len(nrow(unqgeno))){
    if(any(is.na(unqgeno[k,]))) next
    if(!sum(fswid[unqgeno[k,] == 1L]) %% 3L == 0L) next
    if(sum(unqgeno[k,]) == 0L) next
    
    # delete these frameshifts from the GT_aa genotype table
    theseres <- fsres[unqgeno[k,] == 1L]
    theserefaa <- aadf$refAA[match(theseres, aadf$Residue)]
    fscol <- which(mtch == k)
    for(l in seq_along(theseres)){
      GT_aa[fscol, theseres[l]] <- theserefaa[l]
    }
    
    # make a new marker to represent the substitution
    fsrows2 <- fsrows[unqgeno[k,] == 1L]
    these_ref_nt <- Biostrings::DNAStringSet(vardf$Ref[fsrows2])
    these_alt_nt <- Biostrings::DNAStringSet(vardf$Alt[fsrows2])
    if(gnstrand == "+"){
      st <- min(vardf$Position[fsrows2] - vardf$CodonPosition[fsrows2] + 1L) - 3L
      ed <- max(vardf$Position[fsrows2] + width(these_ref_nt) - 1L)
      tmplen <- ed - st + 1L
      if(tmplen %% 3L > 0){
        ed <- ed + 3L - (tmplen %% 3L)
      }
      thisord <- seq_along(fsrows2) # order in which nt subs will be done
      aapos <- ((st - start(gr)) %/% 3L) + 1L
    } else {
      ed <- max(vardf$Position[fsrows2] - 1L + vardf$CodonPosition[fsrows2]) + 3L
      st <- min(vardf$Position[fsrows2] - width(these_ref_nt) + 1L)
      tmplen <- ed - st + 1L
      if(tmplen %% 3L > 0){
        st <- st - 3L + (tmplen %% 3L)
      }
      these_ref_nt <- Biostrings::reverseComplement(these_ref_nt)
      these_alt_nt <- Biostrings::reverseComplement(these_alt_nt)
      thisord <- rev(seq_along(fsrows2))
      aapos <- ((end(gr) - ed) %/% 3L) + 1L
    }
    codons <- GenomicRanges::GRanges(seqnames = seqlevels(gr),
                                     ranges = IRanges::IRanges(start = st, end = ed),
                                     strand = strand(gr))
    codonseq <- fasta[codons] # region in which the sequence might change
    mutseq <- codonseq
    stadj <- 0L
    for(l in thisord){ # loop to modify the nt sequence
      if(gnstrand == "+"){
        st <- vardf$Position[fsrows2[l]] - start(codons) + 1L + stadj
      } else {
        st <- end(codons) - vardf$Position[fsrows2[l]] + 1L + stadj -
          width(these_ref_nt[l]) + 1L
      }
      Biostrings::subseq(mutseq, start = st, width = width(these_ref_nt[l])) <- these_alt_nt[l]
      stadj <- stadj + width(these_alt_nt[l]) - width(these_ref_nt[l])
    }
    cdnaa <- Biostrings::translate(codonseq)
    mutaa <- Biostrings::translate(mutseq)
    
    # add new marker to output
    gn <- unique(aadf$Gene)
    newaadf <- data.frame(Residue = paste(gn, aapos, "multi_indel_inframe", sep = ":"),
                          Gene = gn,
                          Pos = aapos,
                          Type = "multi_indel_inframe",
                          refAA = as.character(cdnaa),
                          Variants = paste(vardf$Variant[fsrows2], collapse = ";"))
    new_GT_aa <- matrix(NA_character_, nrow = nrow(GT_aa), ncol = 1,
                        dimnames = list(rownames(GT_aa), newaadf$Residue))
    new_GT_aa[which(rowSums(thisgeno[,unqgeno[k,] == 1L] == 1) == 0),1] <- as.character(cdnaa)
    new_GT_aa[fscol,1] <- as.character(mutaa)
    tab <- sort(table(new_GT_aa), decreasing = TRUE)
    newaadf$majorAA <- names(tab)[1]
    newaadf$minorAA <- paste(names(tab)[-1], collapse = ";")
    
    aadf <- rbind(aadf, newaadf)
    GT_aa <- cbind(GT_aa, new_GT_aa)
  }
  
  return(list(aadf, GT_aa))
}
