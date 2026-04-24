setwd('~/pshome/IBC1058/')
.libPaths('~/pshome/Rlibs/4.4/')

library(DESeq2)
library(tidyverse)
library(data.table)
library(readr)

dds = readRDS("data/05_rna_proteome/RNA_deseq_obj.Rds")
homer_peaks_ND1 = fread("atac_seq/data/out/homer/NEUROD1/NEUROD1_annotated_peaks.txt")
homer_peaks_ND1_tss = filter(homer_peaks_ND1, Annotation %like% "promoter-TSS" & `Gene Type` == "protein-coding")

target_genes = homer_peaks_ND1_tss$`Nearest Ensembl`
# Subset DESeqDataSet to include only the target genes
rownames(dds) = gsub("\\.\\d*", "", rownames(dds))
dds_target_genes <- dds[rownames(dds) %in% target_genes, ]


# Get normalized counts for target genes
normalized_counts <- counts(dds_target_genes, normalized = TRUE)
rownames(normalized_counts) = mcols(dds_target_genes)$V2

# Log2-transform the counts (adding a small constant to avoid log(0))
log2_counts <- log2(normalized_counts + 1)
log2_counts = drop_na(as.data.frame(log2_counts))

# Create a heatmap using pheatmap
pdf("atac_seq/data/out/homer/NEUROD1/NEUROD1_genes_expression_heatmap.pdf", height = 12, width = 6)
pheatmap::pheatmap(log2_counts, cluster_rows = TRUE, cluster_cols = TRUE,  
         show_rownames = F, show_colnames = TRUE, color = colorRampPalette(c("navy", "white", "firebrick3"))(100))
dev.off()

# create heatmap with only DE genes:
res = results(dds_target_genes, saveCols = 'V2')
degenes = res %>% as.data.frame %>% dplyr::filter(padj <= 1e-10 & abs(log2FoldChange) >= 2) %>% .$V2
log2_counts_de = log2_counts[rownames(log2_counts) %in% degenes,]

pdf("atac_seq/data/out/homer/NEUROD1/NEUROD1_genes_expression_heatmap_DE.pdf", height = 20, width = 6)
pheatmap::pheatmap(log2_counts_de, cluster_rows = TRUE, cluster_cols = TRUE, fontsize_row = 6,
                   show_rownames = T, show_colnames = TRUE, color = colorRampPalette(c("navy", "white", "firebrick3"))(100))
dev.off()

write.table(log2_counts_de, file = 'atac_seq/data/out/homer/NEUROD1/NEUROD1_target_genes_used_for_DE_heatmap.tsv', sep = '\t')



library("EnhancedVolcano")
EnhancedVolcano(res, x = "log2FoldChange", y = "padj", lab = mcols(dds_target_genes)$V2)
ggsave("atac_seq/data/out/homer/NEUROD1/NEUROD1_genes_expression_volcano.pdf")

sum(res$log2FoldChange <= 0, na.rm = T)



# get list of most positively regulated hyperaccessible target genes for further analysis

degenes_tib = res %>% as.data.frame %>% dplyr::filter(padj <= 1e-10 & log2FoldChange >= 2) %>% as_tibble() %>% arrange(-log2FoldChange)
degenes_tib
degenes_tib <- degenes_tib %>% dplyr::rename('gene_name' = 'V2')
write.table(degenes_tib, file = 'atac_seq/data/out/homer/NEUROD1/NEUROD1_target_genes_DE.tsv', sep = '\t')

# gsea
getGSEAinput <- function(df){
  # reading in data from deseq2
  df <- df %>% filter(padj < 0.05)
  # we want the log2 fold change 
  original_gene_list <- df$log2FoldChange
  
  # name the vector
  names(original_gene_list) <- df$V2
  
  # omit any NA values 
  gene_list<-na.omit(original_gene_list)
  
  # sort the list in decreasing order (required for clusterProfiler)
  gene_list = sort(gene_list, decreasing = TRUE)
}

# get ranked LFC list of genes
gsea_in = getGSEAinput(degenes_tib)

# run gsea 
.libPaths('~/pshome/Rlibs/4.3/')
#BiocManager::install('clusterProfiler')
library(clusterProfiler)
ne_prostate = fread('src/230227_prostateNE_signature_beltran_up_only.tsv')
gse_out  <- GSEA(gsea_in, TERM2GENE = ne_prostate)
p = clusterProfiler::gseaplot(gse_out, "Beltran_etal_NE_prostate")
p






