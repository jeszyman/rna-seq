#!/usr/bin/env Rscript
# Tangled from rna-seq.org. Edit the org file, not this file.

library(argparse)
library(tidyverse)
library(clusterProfiler)

parser <- ArgumentParser(description = "GO and KEGG over-representation of the significant genes")
parser$add_argument("--de-results", required = TRUE, help = "DE results TSV (gene, log2FC, padj)")
parser$add_argument("--orgdb", required = TRUE, help = "OrgDb package name (e.g., org.Mm.eg.db)")
parser$add_argument("--gene-id-type", required = TRUE,
                    help = "OrgDb key type of the gene column (e.g., ENSEMBL)")
parser$add_argument("--kegg-organism", required = TRUE,
                    help = "KEGG organism code (e.g., hsa, mmu)")
parser$add_argument("--out-go-tsv", required = TRUE)
parser$add_argument("--out-go-plot", required = TRUE)
parser$add_argument("--out-kegg-tsv", required = TRUE)
parser$add_argument("--out-kegg-plot", required = TRUE)
args <- parser$parse_args()

library(args$orgdb, character.only = TRUE)

de <- read_tsv(args$de_results, show_col_types = FALSE)

# Significant genes for the over-representation tests
sig_genes <- de %>% filter(padj < 0.05) %>% pull(gene) %>% as.character()

# A lookup that fails stops the script. Significant genes that the OrgDb does
# not know are a failed lookup, not an empty result.
orgdb <- get(args$orgdb)
if (!args$gene_id_type %in% keytypes(orgdb)) {
  stop(args$gene_id_type, " is not a key type of ", args$orgdb)
}
if (length(sig_genes) > 0 && !any(sig_genes %in% keys(orgdb, keytype = args$gene_id_type))) {
  stop("none of the ", length(sig_genes), " significant genes is an id of type ",
       args$gene_id_type, " in ", args$orgdb, " (first gene: ", sig_genes[1], ")")
}

# Write one result. A test that found no term writes the column names with no
# rows, and its plot says so.
empty_result <- tibble(ID = character(), Description = character(), GeneRatio = character(),
                       BgRatio = character(), pvalue = double(), p.adjust = double(),
                       qvalue = double(), geneID = character(), Count = integer())
write_result <- function(res, tsv, plot_path, draw, label) {
  res_df <- if (is.null(res)) empty_result else as.data.frame(res)
  readr::write_tsv(res_df, tsv)
  pdf(plot_path)
  if (nrow(res_df) > 0) {
    print(draw(res))
  } else {
    plot.new()
    text(0.5, 0.5, label)
  }
  dev.off()
}

# GO over-representation analysis
go_res <- NULL
if (length(sig_genes) > 0) {
  go_res <- enrichGO(gene = sig_genes, OrgDb = args$orgdb,
                     keyType = args$gene_id_type, ont = "BP",
                     pAdjustMethod = "BH", pvalueCutoff = 0.05)
}
write_result(go_res, args$out_go_tsv, args$out_go_plot,
             function(res) dotplot(res, showCategory = 20, title = "GO Biological Process"),
             "No significant GO terms")

# KEGG over-representation analysis. KEGG takes Entrez gene ids, and
# clusterProfiler reads the pathways from the KEGG web service.
kegg_res <- NULL
if (length(sig_genes) > 0) {
  if (args$gene_id_type == "ENTREZID") {
    entrez_ids <- sig_genes
  } else {
    entrez_ids <- bitr(sig_genes, fromType = args$gene_id_type, toType = "ENTREZID",
                       OrgDb = args$orgdb)$ENTREZID
  }
  kegg_res <- enrichKEGG(gene = entrez_ids, organism = args$kegg_organism,
                         pvalueCutoff = 0.05)
}
write_result(kegg_res, args$out_kegg_tsv, args$out_kegg_plot,
             function(res) barplot(res, showCategory = 20, title = "KEGG Pathways"),
             "No significant KEGG pathways")
