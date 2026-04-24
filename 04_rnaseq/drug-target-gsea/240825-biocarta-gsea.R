
#25 Aug 2024
#Paul SK
# run gsea on biocarta pathways, to identify differing pathways, that could potentially be drugged

# create limma toptable for drug gsea
.libPaths("/Users/paulSK/Documents/03_Bioinformatics/Rlibs/4.3")

# Set working directory
setwd("/Users/paulSK/Documents/03_Bioinformatics/IBC1058/IBC1058_RNAseq_results/240824-drug-target-gsea/")

# load libs
library(DESeq2)
library(clusterProfiler)
library(msigdbr)
library(EnhancedVolcano)

#load dds
load(file = '1058-celllines-rna-deseq.Rdata')


#run deseq and get results
dds <- DESeq(dds)
res <- results(dds,saveCols = 'gene_name')

# prepare gene list for gsea
gene_list <- res$log2FoldChange
names(gene_list) <- res$gene_name
gene_list <- sort(gene_list, decreasing = TRUE)


#obtain gene sets from msigdb
biocarta <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:BIOCARTA") %>% 
  dplyr::select(gs_name, gene_symbol)

# filter NAs
gene_list <- gene_list[!is.na(gene_list)]

# run gsea
gsea_results <- GSEA(gene_list, TERM2GENE = biocarta, pvalueCutoff = 1)



dotplot(gsea_results, showCategory = 10) + ggtitle("GSEA - cp:biocarta")
dotplot(gsea_results, showCategory=10, split=".sign") + facet_grid(.~.sign)

filt_results = gsea_results@result %>% dplyr::filter(ID %like% 'HER|MTOR')

gsea_nes <- gsea_results@result %>% select(ID, NES) %>% slice_max(NES, n=5) %>% arrange(dplyr::desc(NES))
gsea_nes <- rbind(gsea_nes, gsea_results@result %>% select(ID, NES) %>% slice_min(NES, n=5) %>% arrange(dplyr::desc(NES)))
gsea_nes$group <- "EpCAM + vs -"
hallmarktile <- ggplot(gsea_nes, aes(group, ID, fill= NES)) + 
  geom_tile() +
  ggplot2::ggtitle("CP Biocarta") +
  scale_fill_gradient2(low="blue",mid = "white", high="red", name = "NES", limits = c(-3,3)) + 
  geom_text(aes(label=round(NES, 2) )) +
  theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
  theme(panel.border = element_blank())+ ylab("") + xlab("") +
  scale_y_discrete(limits = rev(gsea_nes$ID))
hallmarktile

