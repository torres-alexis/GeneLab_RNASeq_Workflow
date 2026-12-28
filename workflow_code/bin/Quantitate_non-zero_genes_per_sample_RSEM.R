#! /usr/bin/env Rscript
library(tximport)
library(tidyverse)

# Get command line arguments
args <- commandArgs(trailingOnly = TRUE)
assay_suffix <- if (length(args) > 0) args[1] else ""
output_label <- if (length(args) > 1) args[2] else ""
output_suffix <- paste0(output_label, assay_suffix)

#work_dir=""
counts_dir="03-RSEM_Counts"

#setwd(file.path(work_dir))

### Pull in sample names ###
samples <- readLines("samples.txt")

##### Import RSEM Gene Count Data
files <- list.files(counts_dir, pattern = "\\.genes\\.results$", full.names = TRUE)
expected <- paste0(samples, assay_suffix, output_label, ".genes.results")
reordering <- match(expected, basename(files))
if (anyNA(reordering)) {
    stop("Missing RSEM files: ", paste(expected[is.na(reordering)], collapse = ", "))
}
files <- files[reordering]
names(files) <- samples
txi.rsem <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)

##### Export unnormalized gene counts table
#setwd(file.path(counts_dir))
write.csv(txi.rsem$counts,file=paste0('RSEM_Unnormalized_Counts', output_suffix, '.csv'))

##### Count the number of genes with non-zero counts for each sample
rawCounts <- txi.rsem$counts
NumNonZeroGenes <- (as.matrix(colSums(rawCounts > 0), row.names = 1))
colnames(NumNonZeroGenes) <- c("Number of genes with non-zero counts")

##### Export the number of genes with non-zero counts for each sample
#setwd(file.path(counts_dir))
write.csv(NumNonZeroGenes,file=paste0('RSEM_NumNonZeroGenes', output_suffix, '.csv'))

## print session info ##
print("Session Info below: ")
print("")
sessionInfo()