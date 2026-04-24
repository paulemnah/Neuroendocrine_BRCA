# Paul Schwerd-Kleine 11.04.2022


Sys.setenv(http_proxy='http://www-int.dkfz-heidelberg.de:80')
Sys.setenv(https_proxy='http://www-int.dkfz-heidelberg.de:80')
library(msigdbr)
require(DOSE)
library(enrichR)
library(clusterProfiler)
library(tidyverse)
library(ggplot2)
library(data.table)
library(enrichplot)

setwd("/Users/Paul/Documents/03_Bioinformatics/IBC1058/IBC1058_RNAseq_results")
rnaresf <- list.files("results_tables/", pattern = "rna", full.names = T)

rnares <- lapply(rnaresf, read.csv )



names(rnares) <- gsub(".csv|results_rna_", "", lapply(rnaresf, basename))

getGSEAinput <- function(df){
  # reading in data from deseq2
  df <- df %>% filter(padj < 0.05)
  # we want the log2 fold change 
  original_gene_list <- df$log2FoldChange
  
  # name the vector
  names(original_gene_list) <- df$X
  
  # omit any NA values 
  gene_list<-na.omit(original_gene_list)
  
  # sort the list in decreasing order (required for clusterProfiler)
  gene_list = sort(gene_list, decreasing = TRUE)
}



rnares[[1]] %>% filter(X == "EPCAM")
### --> positive LFC is high in Culture1 (EPCAM)

createvulcano <- function(restab, name){
  png(paste0("plots/vulcanoes_pops/vulcano_", name, ".png"), width = 10, height = 12, units = "in", res = 600)
  EnhancedVolcano(restab,
                  lab = restab$X,
                  selectLab = c('EPCAM','ERBB2'),
                  x = 'avg_log2FC',
                  y = 'p_val_adj',
                  xlab = bquote(~Log[2]~ 'fold change'),
                  #   pCutoff = 10e-32,
                  #    FCcutoff = 0.5,
                  #  pointSize = 5.0,
                  pointSize = 1,#c(ifelse(row.names(respnLFC) %in% c("EPCAM","ERBB2$"), 8, 1)),
                  labSize = 5.0,
                  colAlpha = 1,
                  legendPosition = 'right',
                  legendLabSize = 12,
                  legendIconSize = 5.0,
                  drawConnectors = TRUE,
                  widthConnectors = 0.75,
                  maxoverlapsConnectors = 5,
                  title = "Differential Gene Expression between epithelial subclones"
  )
  dev.off()
}





### neuroendocrine geneset
ne_gs = jsonlite::fromJSON("230227_neuroendocrine_tumor_geneset.json")
t2g_ne = ne_gs$associations$gene %>% dplyr::select(symbol)
t2g_ne$term = "harmonizome_DISEASES_neuroendocrine_tumor"
colnames(t2g_ne)[1] = "gene" 
t2g_ne =  t2g_ne[,c(2,1)]

ne_prostate = read.csv("230227_prostateNE_signature.csv",header = T)
colnames(ne_prostate) = c("gene_symbol", 'inclcrit', 'DNA', 'RNA', 'meth', 'ar', 'pval')
ne_prostate = ne_prostate %>% dplyr::filter(RNA == "Over-expressed") %>% select(gene_symbol)
ne_prostate$gs_name = "Beltran_etal_NE_prostate"
ne_prostate =  ne_prostate[,c(2,1)]

write.table(ne_prostate, file = '230227_prostateNE_signature_beltran_up_only.csv', row.names = F, quote = F)


names(t2g_ne) = c("gs_name","gene_symbol")
t2g_ne = rbind(t2g_ne, ne_prostate)
t2g_necomb = t2g_ne %>% filter(!duplicated(gene_symbol))

t2g_necomb$gs_name = "combined_NE_sig"
t2g_ne = rbind(t2g_ne, t2g_necomb)

t2g_NEUROD1 = read.csv(file = 'NeuroD1_signature.csv') %>% dplyr::select(`Gene.Name`)
t2g_NEUROD1$gs.name = "NEUROD1_ChIP_targets"
t2g_NEUROD1 = t2g_NEUROD1[,c(2,1)]
names(t2g_NEUROD1) =c("gs_name","gene_symbol")

####


h_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, gene_symbol)
curated_t2g <- msigdbr(species = "Homo sapiens", category = "C2") %>% 
  dplyr::select(gs_name, gene_symbol)
tf_t2g = msigdbr(species = "human", category = "C3") %>% filter(gs_subcat %like% "TFT") %>% dplyr::distinct(gs_name, gene_symbol) %>% as.data.frame()
mirna_t2g = msigdbr(species = "human", category = "C3") %>% filter(gs_subcat %like% "MIR") %>% dplyr::distinct(gs_name, gene_symbol) %>% as.data.frame()
onco_t2g <- msigdbr(species = "Homo sapiens", category = "C6") %>% 
  dplyr::select(gs_name, gene_symbol)

t2glist <- list(h_t2g, curated_t2g, tf_t2g, mirna_t2g, onco_t2g, t2g_ne, t2g_NEUROD1)
names(t2glist) <- c("Hallmark", "C2_curated", "C3_TFs", "C3_miRNAs", "C6_onco", "Neuroendocrine", "NEUROD1")


create_gsea_tiles <- function(namedLFCvector, t2g, setname, groupname){
  gse_out  <- GSEA(namedLFCvector, TERM2GENE = t2g)
  gsea_nes <- gse_out@result %>% select(ID, NES) %>% slice_max(NES, n=5) %>% arrange(dplyr::desc(NES))
  gsea_nes <- rbind(gsea_nes, gse_out@result %>% select(ID, NES) %>% slice_min(NES, n=5) %>% arrange(dplyr::desc(NES)))
  gsea_nes$group <- groupname
  gseatile <- ggplot(gsea_nes, aes(group, ID, fill= NES)) + 
    geom_tile() +
    ggplot2::ggtitle(setname) +
    scale_fill_gradient2(low="blue",mid = "white", high="red", name = "NES", limits = c(-4,4)) + 
    geom_text(aes(label=round(NES, 2) )) +
    theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
    theme(panel.border = element_blank())+ ylab("") + xlab("") +
    scale_y_discrete(limits = rev(gsea_nes$ID))
  #ggsave(gseatile, filename = paste0("plots/221108_GSEA_tiles/GSEA_", groupname, "_", setname, ".png"), dpi = "retina")
  print(gseatile)
}

# create a list of ranked gene lists as input for gsea
GSEAin <- lapply(rnares, getGSEAinput)
GSEAin <- GSEAin[names(GSEAin) != "cultures2vs3"]

# run gsea and directly create output
for (setname in names(t2glist)){
  t2g <- t2glist[[setname]]
  for (groupname in names(GSEAin)){
    create_gsea_tiles(GSEAin[[groupname]], t2g = t2g, setname = setname, groupname = groupname)
  }
}


# reverse order for plotting purposes (such that stuff enriched in neuroendocrine cultures will be on the right)
GSEAin_ne_vs_e = rev(GSEAin[["culture1vs2and3"]])*-1


gse_out  <- GSEA(GSEAin_ne_vs_e, TERM2GENE = rbind(h_t2g, t2g_ne))

allNES = gse_out@result %>% select(ID, NES, p.adjust)

allNES$ID = reorder(as.factor(allNES$ID), allNES$NES, decreasing = F)
plt = ggplot(allNES, aes(x=NES, y=ID, fill = p.adjust)) + geom_col() + ggtitle(paste0("GSEA for geneset Beltran_etal_NE_prostate"))
print(plt)

p = clusterProfiler::gseaplot(gse_out, "Beltran_etal_NE_prostate")
p + theme(title = "Beltran et al. Signature of neuroendocrine transdifferentiation")


ggsave("plots/230227_GSEA_plot_neuroendocrine_differentiation.pdf")


# use enrichplot package to try if it looks nicer
gs_number = which(gse_out@result$ID ==  "Beltran_etal_NE_prostate")
p1 <- gseaplot(gse_out, geneSetID = gs_number, by = "runningScore", title = "Beltran et al. Signature of neuroendocrine transdifferentiation")
p2 <- gseaplot(gse_out, geneSetID = gs_number, by = "preranked", title = NULL) + ylab("log2 fold change")
#p3 <- gseaplot(gse_out, geneSetID = "Beltran_etal_NE_prostate", title = NULL)
#cowplot::plot_grid(p1, p2, p3, ncol=1, labels=LETTERS[1:3])
p = ggpubr::ggarrange(p1,p2,ncol = 1, heights = c(0.6, 0.4), align = "v")
p + annotate("text", x=0.9, y=0.9, label = paste0("NES = ", round(gse_out@result$NES[gs_number],2), "\nq-value = ", round(gse_out@result$qvalue[gs_number],digits=4))) +
  annotate("text", x=0.95, y=0.135, label = "+/+", colour = "#808080", size = 6) +
  annotate("text", x=0.083, y=0.135, label = "+/-", colour = "#FC9898", size = 6) +
  annotate("text", x=0.083, y=0.11, label = "-/-", colour = "#FC6666", size = 6) 
ggsave("figure/4D_GSEA_plot_neuroendocrine_differentiation_update.pdf")



#rnares_up <- lapply(rnares, function(x) dplyr::filter(x, padj < 0.05 & log2FoldChange > 2))
#rnares_down <- lapply(rnares, function(x) dplyr::filter(x, padj < 0.05 & log2FoldChange < -2))
#
#
#library(VennDiagram)
#venn.diagram(lapply(rnares_up, function(x) dplyr::select(x, "X") %>% unlist()), filename = "~/Desktop/Venn_UP.tif", #main = "Genes up in Culture 1")
#venn.diagram(lapply(rnares_down, function(x) dplyr::select(x, "X") %>% unlist()), filename = "~/Desktop/Venn_DOWN#.tif", main = "Genes down in Culture 1")
#
#rnares_up <- rnares_up[names(rnares_up) != "cultures2vs3"]
#enrich_up <- lapply(rnares_up, function(x) enricher(gene = x$X, TERM2GENE = msigdbr_t2g))
#lapply(enrich_up, dotplot)#, showCategory=10, split=".sign") + facet_grid(.~.sign)
#
#rnares_down <- rnares_down[names(rnares_down) != "cultures2vs3"]
#enrich_down <- lapply(rnares_down, function(x) enricher(gene = x$X, TERM2GENE = msigdbr_t2g))
#lapply(enrich_down, dotplot)#, showCategory=10, split=".sign") + facet_grid(.~.sign)

