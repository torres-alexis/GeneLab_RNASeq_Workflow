#! /usr/bin/env Rscript
library(tximport)
library(tidyverse)

# Get command line arguments
args <- commandArgs(trailingOnly = TRUE)
samples <- readLines(args[1])
assay_suffix <- args[2]
output_label <- args[3]
output_suffix <- paste0(output_label, assay_suffix)

##### Import RSEM Gene Count Data
files <- args[-(1:3)]
expected <- paste0(samples, assay_suffix, output_label, ".genes.results")
reordering <- match(expected, basename(files))
if (anyNA(reordering)) {
    stop("Missing RSEM files: ", paste(expected[is.na(reordering)], collapse = ", "))
}
files <- files[reordering]
names(files) <- samples
txi.rsem <- tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)

##### Export unnormalized gene counts table
write.csv(txi.rsem$counts,file=paste0('RSEM_Unnormalized_Counts', output_suffix, '.csv'))

##### Count the number of genes with non-zero counts for each sample
rawCounts <- txi.rsem$counts
NumNonZeroGenes <- (as.matrix(colSums(rawCounts > 0), row.names = 1))
colnames(NumNonZeroGenes) <- c("Number of genes with non-zero counts")

##### Export the number of genes with non-zero counts for each sample
write.csv(NumNonZeroGenes,file=paste0('RSEM_NumNonZeroGenes', output_suffix, '.csv'))

## print session info ##
print("Session Info below: ")
print("")
sessionInfo()