#!/usr/bin/env Rscript
# Tangled from rna-seq.org. Edit the org file, not this file.

library(argparse)
library(tximport)

parser <- ArgumentParser(description = "Import Salmon quant.sf files via tximport")
parser$add_argument("--quant-files", nargs = "+", required = TRUE,
                    help = "Space-separated Salmon quant.sf file paths")
parser$add_argument("--library-ids", nargs = "+", required = TRUE,
                    help = "Library id of each quant.sf file, in the same order")
parser$add_argument("--gtf", required = TRUE,
                    help = "GTF annotation file for tx2gene mapping")
parser$add_argument("--out-rds", required = TRUE,
                    help = "Output RDS file path for tximport object")
args <- parser$parse_args()

# Name the quant files by the library ids the rule gives
quant_files <- args$quant_files
if (length(quant_files) != length(args$library_ids)) {
  stop("--quant-files has ", length(quant_files), " files and --library-ids has ",
       length(args$library_ids), " ids")
}
if (anyDuplicated(args$library_ids) > 0) {
  stop("--library-ids holds a library more than once")
}
names(quant_files) <- args$library_ids

# Build tx2gene from GTF
gtf <- rtracklayer::import(args$gtf)
tx2gene <- unique(data.frame(
  TXNAME = gtf$transcript_id[!is.na(gtf$transcript_id)],
  GENEID = gtf$gene_id[!is.na(gtf$transcript_id)]
))

# Run tximport
txi <- tximport(quant_files, type = "salmon", tx2gene = tx2gene)

# Save
saveRDS(txi, file = args$out_rds)
