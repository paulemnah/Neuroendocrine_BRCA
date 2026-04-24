

# use results of the 1058 RNAseq experiment and a published dataset of NEUROD1 OE to find 
# consensus upregulated genes (pataskar et al. ). doi 10.15252/embj.201591206
Sys.setenv(http_proxy='http://www-int.dkfz-heidelberg.de:80')
Sys.setenv(https_proxy='http://www-int.dkfz-heidelberg.de:80')
library(tidyverse)
library(data.table)

setwd("~/Documents/03_Bioinformatics/IBC1058/IBC1058_RNAseq_results")
rnaresf <- list.files("results_tables/", pattern = "rna", full.names = T)

rnares <- lapply(rnaresf, read.csv )



names(rnares) <- gsub(".csv|results_rna_", "", lapply(rnaresf, basename))


EP_vs_NE = rnares$culture1vs2and3

names(EP_vs_NE)[1] = "gene_names"

OE_1058 = EP_vs_NE %>% filter(padj < 0.05 & log2FoldChange < 1.5) %>% .$gene_names


# pataskar et al. OE genes
pataskar = fread(file = "pataskar_etal_EMBJ-NeuroD1.csv") %>% .[,1:7]
pataskar_OE = pataskar %>% filter(padj < 0.05 & log2FoldChange > 1.5) %>% .$`GENE NAME`


consensus = intersect(toupper(OE_1058),toupper(pataskar_OE))  %>% sort()

consensus_df = EP_vs_NE[which(EP_vs_NE$gene_names %in% consensus),] %>% as_tibble()


consensus_df_padj <- consensus_df %>% 
  arrange(padj)

write.csv(consensus, file = "NEUROD1/240206_NEUROD1_consensus_target_genes.csv")

write.csv(consensus_df_padj, file = "NEUROD1/240206_NEUROD1_consensus_targets_df_by_padj.csv")

