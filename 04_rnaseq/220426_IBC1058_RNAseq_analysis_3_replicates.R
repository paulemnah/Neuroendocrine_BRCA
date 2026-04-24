## ----setup, include=FALSE----------------------------------------------------------
setwd('/Users/Paul/Documents/03_Bioinformatics/IBC1058/IBC1058_RNAseq_results')



## ----bioc1-------------------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
#BiocManager::install("DESeq2")
library(DESeq2)
library(tidyverse)
library(data.table)
library(readr)

# colour palette to use
cbPalette <- RColorBrewer::brewer.pal(12, "Paired")

## ----datimport1--------------------------------------------------------------------
getwd()
files = list.files("raw_counts", pattern = "*featureCounts.tsv", full.names = T)

## Function for reading in files
read_sample <- function(file.name) {
  ## Extract the sample name for naming the column
  sample.name <- strsplit(file.name, ".", fixed = TRUE)[[1]][1]
  ## Read the data, setting the 'transcript_id' as row.names (column 1)
  sample <- read.table(file.name, header = FALSE, sep="\t", row.names = NULL)
  ## Rename the count column
  names(sample)[9] <- sample.name
  ## Return a subset containing the 'transcript_id' and sample name columns
  return(sample[c(4,9)])
}

## Read the FIRST sample
dataset <- read_sample(files[1])

## Read first sample group (6)
for (file.name in files[2:length(files)]){
sample <- read_sample(file.name)
  dataset <- merge(dataset, sample, by = 1, sort = FALSE)
}

#rename ID column and add gene names (uncomment last 4 lines to do so)
names(dataset)[1] <- "gene_id"

fulltable = read.delim(files[1], header = T, sep="\t", row.names = NULL)
# names(fulltable)[4] = "gene_id"
# names(fulltable)[7] = "name"
# dataset = merge(dataset, fulltable[,c(4,7)], by = "gene_id")
# 


## ----define_coldata1---------------------------------------------------------------

row.names(dataset) = dataset$gene_id
dataset = subset(dataset, select=-c(gene_id))

## 
cts = dataset
#colnames(cts) <- gsub("raw_counts//patient-derived-|_K26K-N9SB5N","", colnames(cts))
colnames(cts) <- paste0(rep(c("EpCAM+Her2+","EpCAM-Her2+","EpCAM-Her2-"), each= 3), "_", rep(c(1:3), times = 3))


coldata = data.frame(row.names = colnames(cts))

#coldata$population = as.factor(c("doublepos","doublepos", "posneg","posneg", "doubleneg" , "doubleneg"))
#coldata$population = as.factor(gsub("raw_counts//patient-derived-|-0.*_K26K-N9SB5N.fpkm_tpm.featureCounts.tsv", "", x = files))
coldata$population = as.factor(rep(c("EpCAMposHer2pos","EpCAMnegHer2pos","EpCAMnegHer2neg"), each= 3))
coldata$replicate = as.factor(gsub("raw_counts//patient-derived-culture.*-0|_K26K-N9SB5N.fpkm_tpm.featureCounts.tsv", "", x = files))
coldata$EpCAM = as.factor(rep(c("positive", "negative", "negative"), each=3))


#is naming consistent? 
#also make sure order is the same between coldata and dataset
all(rownames(coldata) %in% colnames(cts))
all(rownames(coldata) == colnames(cts))

### if order is wrong, reorder
#cts <- cts[, rownames(coldata)]
#all(rownames(coldata) == colnames(cts))



 ## ----create_dds1-------------------------------------------------------------------
 #library("DESeq2")
 dds <- DESeqDataSetFromMatrix(countData = cts,
                               colData = coldata,
                               design = ~ population)
 dds
 
 
 ## ----annotate1---------------------------------------------------------------------
 featureData <- data.frame(fulltable[7])
 colnames(featureData) <- "gene"
 mcols(dds) <- DataFrame(mcols(dds), featureData)
 mcols(dds)
 
 
 
 ## ----pre_filter1-------------------------------------------------------------------
 keep <- rowSums(counts(dds)) >= 10
 dds <- dds[keep,]
 
 
 ## ----DE----------------------------------------------------------------------------
 dds <- DESeq(dds)
# res13 <- results(dds, contrast=c("population","EpCAMposHer2pos","EpCAMnegHer2neg"))
# res13LFC <- lfcShrink(dds, coef = "population_EpCAMposHer2pos_vs_EpCAMnegHer2neg", type="ashr")
# res13
# 
# res23 <- results(dds, contrast=c("population","EpCAMnegHer2pos","EpCAMnegHer2neg"))
# res23LFC <- lfcShrink(dds, coef = "population_EpCAMnegHer2pos_vs_EpCAMnegHer2neg", type="ashr")
# 
#res12LFC <- lfcShrink(dds, coef = "population_EpCAMnegHer2neg_vs_EpCAMnegHer2pos", type="apeglm")
# 

res_13 <- lfcShrink(dds, contrast=c("population","EpCAMposHer2pos","EpCAMnegHer2neg"), type = "ashr")
rownames(res_13) <- mcols(dds)$gene
write.csv(res_13, "results_tables/results_rna_cultures1vs3.csv", row.names = T)
res_12 <- lfcShrink(dds, contrast=c("population","EpCAMposHer2pos","EpCAMnegHer2pos"), type = "ashr")
rownames(res_12) <- mcols(dds)$gene
write.csv(res_12, "results_tables/results_rna_cultures1vs2.csv", row.names = T)
res_23 <- lfcShrink(dds, contrast=c("population","EpCAMnegHer2neg","EpCAMnegHer2pos"), type = "ashr")
rownames(res_23) <- mcols(dds)$gene
write.csv(res_23, "results_tables/results_rna_cultures2vs3.csv", row.names = T)




### analysis by EPCAM + / - #############################################################

## ----create_dds2-------------------------------------------------------------------
library("DESeq2")
dds <- DESeqDataSetFromMatrix(countData = cts,
                              colData = coldata,
                              design = ~ EpCAM)
dds

# dds


## ----annotate----------------------------------------------------------------------
featureData <- data.frame(fulltable[7])
mcols(dds) <- DataFrame(mcols(dds), featureData)
mcols(dds)



## ----pre_filter2-------------------------------------------------------------------
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]


## ----DE2---------------------------------------------------------------------------
dds <- DESeq(dds)
resultsNames(dds)
respn <- results(dds)
respnLFC <- lfcShrink(dds, coef = "EpCAM_positive_vs_negative", type="ashr")
respnLFC
rownames(respnLFC) <- mcols(dds)$name
write.csv(respnLFC, "results_tables/results_rna_culture1vs2and3.csv")




## ----------------------------------------------------------------------------------
#  BiocManager::install('EnhancedVolcano')
library("EnhancedVolcano")

  EnhancedVolcano(respnLFC,
    lab = rownames(respnLFC),
    x = 'log2FoldChange',
    y = 'pvalue')



## ----------------------------------------------------------------------------------
  celltype1 <- c('EPCAM','HER2')
  
png("plots/volcanoplotepcamher2.png", width = 10, height = 12, units = "in", res = 600)
  EnhancedVolcano(respnLFC,
    lab = mcols(dds)$name,
  #  selectLab = c('EPCAM','HER2'),
    x = 'log2FoldChange',
    y = 'pvalue',
    xlab = bquote(~Log[2]~ 'fold change'),
   pCutoff = 10e-32,
    FCcutoff = 2.0,
  #  pointSize = 5.0,
  pointSize = c(ifelse(mcols(dds)$name %in% c("EPCAM","ERBB2"), 8, 1)),
    labSize = 5.0,
    colAlpha = 1,
    legendPosition = 'right',
    legendLabSize = 12,
    legendIconSize = 5.0,
    drawConnectors = TRUE,
    widthConnectors = 0.75,
  maxoverlapsConnectors = 5
    
    )

dev.off()


# save for RNA analysis
ddsrna <- dds
respnLFCrna <- respnLFC
rownames(respnLFCrna) <- mcols(ddsrna)$name
respnLFCrna
write.csv(respnLFCrna, "plots/221010_results_rna_deseq.csv")











########################################
## integrate proteome ##################
########################################

files = list.files("proteomics_tasneem/", pattern = "*proteomics_rawdata.csv", full.names = T)

proteo_cts <- read.csv(files)

#colnames(proteo_cts) <- gsub("\\.", "_", colnames(proteo_cts))



## ----define_coldata1---------------------------------------------------------------

#drop NAs, non-unique gene names
proteo_cts <- proteo_cts[!is.na(proteo_cts$Gene_names),]
proteo_cts <- proteo_cts[-which(proteo_cts$Gene_names == ""),]
proteo_cts <- proteo_cts[!duplicated(proteo_cts$Gene_names),]
row.names(proteo_cts) = proteo_cts$Gene_names
proteo_cts = subset(proteo_cts, select=-c(Gene_names, Protein_IDs, Majority_protein_IDs, Protein_names, Fasta_headers))

#for now only work with 1058 data
proteo_cts = proteo_cts[,which(colnames(proteo_cts) %like% "IBC1058")]
#colnames(proteo_cts) <- gsub("___", "_high_", colnames(proteo_cts))
#colnames(proteo_cts) <- gsub("__", "_", colnames(proteo_cts))
#colnames(proteo_cts) <- gsub("HER2-)", "HER2-high)", colnames(proteo_cts))


coldata = data.frame(row.names = colnames(proteo_cts))

#coldata$population = as.factor(c("doublepos","doublepos", "posneg","posneg", "doubleneg" , "doubleneg"))
coldata$population = as.factor(rep(c("EpCAMposHer2pos","EpCAMnegHer2pos","EpCAMnegHer2neg"), each= 3))
coldata$replicate = as.factor(gsub("IBC1058_E.*?_", "", x = colnames(proteo_cts)))
coldata$EpCAM = as.factor(rep(c( "positive", "negative", "negative"), each=3))


#is naming consistent? 
#also make sure order is the same between coldata and dataset
all(rownames(coldata) %in% colnames(proteo_cts))
all(rownames(coldata) == colnames(proteo_cts))


### if order is wrong, reorder
#proteo_cts <- proteo_cts[, rownames(coldata)]
#all(rownames(coldata) == colnames(proteo_cts))


#replace NAs with 0 
proteo_cts[is.na(proteo_cts)] <- 0
#proteo_cts <- as.integer(is.na(proteo_cts))
proteo_cts <- as.data.frame(proteo_cts)



## ----create_dds2-------------------------------------------------------------------
library("DESeq2")
dds <- DESeqDataSetFromMatrix(countData = proteo_cts,
                              colData = coldata,
                              design = ~ EpCAM)
dds


## ----annotate----------------------------------------------------------------------
#featureData <- data.frame(fulltable[7])
# mcols(dds) <- DataFrame(mcols(dds), featureData)
 mcols(dds)



## ----pre_filter2-------------------------------------------------------------------
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]


## ----DE2---------------------------------------------------------------------------
dds <- DESeq(dds)
respn <- results(dds)
respnLFC <- lfcShrink(dds, coef = "EpCAM_positive_vs_negative", type="apeglm")
respnLFC




######### find surface proteins #########
surface_protein_atlas <- read_csv("surface_proteins/surface_proteins_CSPA.csv") %>% filter(`CSPA category` == "1 - high confidence")

surfaceome <- respnLFC[row.names(respnLFC) %in% surface_protein_atlas$`ENTREZ gene symbol`,]

surfaceome <- surfaceome[order(surfaceome$log2FoldChange, decreasing = T), ]
surfaceome

write.csv(data.frame(surfaceome), "surface_proteins/surface_proteome_IBC1058_epcam+vsepcam-.csv")

tabprotcount = proteo_cts
tabprotcount$mean_counts_in_EpCam_neg_pops <-  rowSums(tabprotcount[,4:9])/6
tabprotcount$mean_counts_in_EpCam_pos_pops <-  rowSums(tabprotcount[,1:3])/3
tabprotcount <- tabprotcount[row.names(tabprotcount) %in% surface_protein_atlas$`ENTREZ gene symbol`,]
tabprotcount <- tabprotcount[order(tabprotcount$mean_counts_in_EpCam_neg_pops, decreasing = T), ]
write.csv(tabprotcount, "surface_proteins/surface_proteome_IBC1058.csv")
#EpCAMlowprotcts <- proteo_cts %>% select(starts_with("IBC1058_EPCAMlow"))
#keep <- rowSums(EpCAMlowprotcts) >= 10
#EpCAMlowprotcts <- EpCAMlowprotcts[keep,]
#EpCAMlowprotcts <- EpCAMlowprotcts[row.names(EpCAMlowprotcts) %in% surface_protein_atlas$`ENTREZ #gene symbol`,]
#EpCAMlowprotcts$genes <- rownames(EpCAMlowprotcts)


#######################################


## ----------------------------------------------------------------------------------
#DESeq2::plotMA(respn)


## ----------------------------------------------------------------------------------
#DESeq2::plotMA(respnLFC)


## ----------------------------------------------------------------------------------
#  BiocManager::install('EnhancedVolcano')
library("EnhancedVolcano")

EnhancedVolcano(respnLFC,
                lab = rownames(respnLFC),
                x = 'log2FoldChange',
                y = 'pvalue')



## ----------------------------------------------------------------------------------
celltype1 <- c('EPCAM','HER2')

png("plots/proteome/volcanoplotepcamher2.png", width = 10, height = 12, units = "in", res = 600)
EnhancedVolcano(respnLFC,
              lab = row.names(respnLFC),
                #  selectLab = c('EPCAM','HER2'),
                x = 'log2FoldChange',
                y = 'pvalue',
                xlab = bquote(~Log[2]~ 'fold change'),
                pCutoff = 10e-32,
                FCcutoff = 5.0,
                #  pointSize = 5.0,
                pointSize = c(ifelse(row.names(respnLFC) %in% c("EPCAM","ERBB2$"), 8, 1)),
                labSize = 5.0,
                colAlpha = 1,
                legendPosition = 'right',
                legendLabSize = 12,
                legendIconSize = 5.0,
                drawConnectors = TRUE,
                widthConnectors = 0.75,
                maxoverlapsConnectors = 5
                
)

dev.off()


# save for protein analysis
respnLFCproteo <- respnLFC







#### filter datasets for those that are DE in both RNA and protein ######
rownames(respnLFCrna) <- mcols(ddsrna)$name
DEgenesRNA <- mcols(ddsrna)$name[which(respnLFCrna$pvalue <= 10e-32 & abs(respnLFCrna$log2FoldChange) > 5)]
DEgenesProt <- rownames(respnLFCproteo)[which(respnLFCproteo$pvalue <= 10e-32 & abs(respnLFCproteo$log2FoldChange) > 5)]

respnLFCproteofilt <- respnLFCproteo[which(row.names(respnLFCproteo) %in% DEgenesRNA),]
respnLFCrnafilt <- respnLFCrna[which(row.names(respnLFCrna) %in% DEgenesProt),]



### protein volcano
png("plots/proteome/volcanoplotfiltered.png", width = 10, height = 12, units = "in", res = 600)
EnhancedVolcano(respnLFCproteofilt,
                lab = row.names(respnLFCproteofilt),
                #  selectLab = c('EPCAM','HER2'),
                x = 'log2FoldChange',
                y = 'pvalue',
                xlab = bquote(~Log[2]~ 'fold change'),
                pCutoff = 10e-32,
                FCcutoff = 10.0,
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
                title = "Proteome filtered by RNA"
)
dev.off()


### rna volcano
png("plots/rnavolcanoplotfiltered.png", width = 10, height = 12, units = "in", res = 600)
EnhancedVolcano(respnLFCrnafilt,
                lab = row.names(respnLFCrnafilt),
                #  selectLab = c('EPCAM','HER2'),
                x = 'log2FoldChange',
                y = 'pvalue',
                xlab = bquote(~Log[2]~ 'fold change'),
                pCutoff = 10e-32,
                FCcutoff = 5.0,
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
                title = "RNA filtered by Proteome"
)
dev.off()

write.csv(respnLFCrnafilt, "plots/respnLFCrnafilt.csv")
write.csv(respnLFCproteofilt, "plots/proteome/respnLFCproteofilt.csv")
#respnLFCrnafilt <- read.csv("plots/respnLFCrnafilt.csv")
#respnLFCproteofilt <- read.csv("plots/proteome/respnLFCproteofilt.csv")
# respnLFCmerged <- full_join(as.data.frame(respnLFCrnafilt), as.data.frame(respnLFCproteofilt), by=)

DEgenes_union <- union(DEgenesRNA, DEgenesProt)
respnLFCrnaUnion <- dplyr::filter(as.data.frame(respnLFCrna), rownames(respnLFCrna) %in% DEgenes_union)
respnLFCprotUnion <- dplyr::filter(as.data.frame(respnLFCproteo), rownames(respnLFCproteo) %in% DEgenes_union)

write.csv(respnLFCrnaUnion, "plots/respnLFCrnaUnion.csv")
write.csv(respnLFCprotUnion, "plots/proteome/respnLFCprotUnion.csv")







## enrichment analysis #########

# prepare data, less stringently
DEgenesRNA <- mcols(ddsrna)$name[which(respnLFCrna$pvalue <= 10e-4 & abs(respnLFCrna$log2FoldChange) > 2)]
DEgenesProt <- rownames(respnLFCproteo)[which(respnLFCproteo$pvalue <= 10e-4 & abs(respnLFCproteo$log2FoldChange) > 2)]

respnLFCproteofilt <- respnLFCproteo[which(row.names(respnLFCproteo) %in% DEgenesRNA),]
respnLFCrnafilt <- respnLFCrna[which(row.names(respnLFCrna) %in% DEgenesProt),]

#BiocManager::install("clusterProfiler")
#BiocManager::install("pathview")
#BiocManager::install("enrichplot")
library(clusterProfiler)
library(enrichplot)
# we use ggplot2 to add x axis labels (ex: ridgeplot)
library(ggplot2)

# SET THE DESIRED ORGANISM HERE
organism = "org.Hs.eg.db"
#BiocManager::install(organism, character.only = TRUE)
library(organism, character.only = TRUE)

# reading in data from deseq2
df = respnLFCrna

# we want the log2 fold change 
original_gene_list <- df$log2FoldChange

# name the vector
names(original_gene_list) <- rownames(df)

# omit any NA values 
gene_list<-na.omit(original_gene_list)

# sort the list in decreasing order (required for clusterProfiler)
gene_list = sort(gene_list, decreasing = TRUE)

# keytypes available
AnnotationDbi::keytypes(org.Hs.eg.db) 
gse_GO_rna <- gseGO(geneList=gene_list, 
             ont ="ALL", 
             keyType = "SYMBOL", 
             eps = 0,
             nPermSimple = 10000, 
             minGSSize = 3, 
             maxGSSize = 800, 
             pvalueCutoff = 0.05, 
             verbose = TRUE, 
             OrgDb = org.Hs.eg.db, 
             pAdjustMethod = "none")


require(DOSE)
dotplot(gse_GO_rna, showCategory=10, split=".sign") + facet_grid(.~.sign)
sm <- pairwise_termsim(gse_GO_rna)
emapplot(sm, showCategory = 10)
ridgeplot(gse_GO_rna, showCategory = 10) + labs(x = "enrichment distribution")


# hallmark genes GSEA
library(msigdbr)
H_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, gene_symbol)
head(H_t2g)

gse_hallmark <- GSEA(gene_list, TERM2GENE = H_t2g)
head(gse_hallmark)
dotplot(gse_hallmark, showCategory=10, split=".sign") + facet_grid(.~.sign)

png("plots/GSEA_ridgeplot_Hallmark.png", width = 12, height = 12, units = "in", res = 600)
ridgeplot(gse_hallmark) + labs(x = "enrichment distribution")
dev.off()


# oncogenic genes GSEA
C6_t2g <- msigdbr(species = "Homo sapiens", category = "C6") %>% 
  dplyr::select(gs_name, gene_symbol)
head(C6_t2g)

gse_onco <- GSEA(gene_list, TERM2GENE = C6_t2g)
head(gse_onco)
dotplot(gse_onco, showCategory=10, split=".sign") + facet_grid(.~.sign)
ridgeplot(gse_onco) + labs(x = "enrichment distribution")


# cell types gsea
C8_t2g <- msigdbr(species = "Homo sapiens", category = "C8") %>% 
  dplyr::select(gs_name, gene_symbol)
head(C8_t2g)

gse_celltypes <- GSEA(gene_list, TERM2GENE = C8_t2g)
dotplot(gse_celltypes, showCategory=10, split=".sign") + facet_grid(.~.sign)


# curated sets gsea
C2_t2g <- msigdbr(species = "Homo sapiens", category = "C2") %>% 
  dplyr::select(gs_name, gene_symbol)
head(C2_t2g)

gse_curatedsets <- GSEA(gene_list, TERM2GENE = C2_t2g)
dotplot(gse_curatedsets, showCategory=10, split=".sign") + facet_grid(.~.sign)


# create tile plots

#1 hallmark genes
gsea_nes <- gse_hallmark@result %>% select(ID, NES) %>% slice_max(NES, n=5) %>% arrange(dplyr::desc(NES))
gsea_nes <- rbind(gsea_nes, gse_hallmark@result %>% select(ID, NES) %>% slice_min(NES, n=5) %>% arrange(dplyr::desc(NES)))
gsea_nes$group <- "EpCAM + vs -"
hallmarktile <- ggplot(gsea_nes, aes(group, ID, fill= NES)) + 
  geom_tile() +
  ggplot2::ggtitle("H Hallmark Gene Sets") +
  scale_fill_gradient2(low="blue",mid = "white", high="red", name = "NES", limits = c(-3,3)) + 
  geom_text(aes(label=round(NES, 2) )) +
  theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
  theme(panel.border = element_blank())+ ylab("") + xlab("") +
  scale_y_discrete(limits = rev(gsea_nes$ID))
hallmarktile

#2 GO_tiles
gsea_nes <- gse_GO@result %>% select(Description, NES) %>% slice_max(NES, n=5) %>% arrange(dplyr::desc(NES))
gsea_nes <- rbind(gsea_nes, gse_GO@result %>% select(Description, NES) %>% slice_min(NES, n=5) %>% arrange(dplyr::desc(NES)))
gsea_nes$group <- "EpCAM + vs -"
go_tile <- ggplot(gsea_nes, aes(group, Description, fill= NES)) + 
  geom_tile() +
  scale_fill_gradient2(low="blue",mid = "white", high="red", name = "NES", limits = c(-3,3)) + 
  geom_text(aes(label=round(NES, 2) )) +
  theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
  theme(panel.border = element_blank())+ ylab("") + xlab("") +
  scale_y_discrete(limits = rev(gsea_nes$Description))
go_tile

#3 onco_tiles
gsea_nes <- gse_onco@result %>% select(ID, NES, p.adjust) %>% slice_max(NES, n=5) %>% arrange(dplyr::desc(NES))
gsea_nes <- rbind(gsea_nes, gse_onco@result %>% select(ID, NES, p.adjust) %>% slice_min(NES, n=5) %>% arrange(dplyr::desc(NES)))
gsea_nes$group <- "EpCAM + vs -"
oncotile <- ggplot(gsea_nes, aes(group, ID, fill= NES)) + 
  geom_tile() +
  scale_fill_gradient2(low="blue",mid = "white", high="red", name = "NES", limits = c(-3,3)) + 
  geom_text(aes(label=round(NES, 2) )) +
  theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
  theme(panel.border = element_blank())+ ylab("") + xlab("") +
  scale_y_discrete(limits = rev(gsea_nes$ID))
oncotile

#4 cell type gene sets


gsea_nes <- gse_celltypes@result %>% select(ID, Description, NES, p.adjust) %>% slice_max(NES, n=5) %>% arrange(dplyr::desc(NES))
gsea_nes <- rbind(gsea_nes, gse_celltypes@result %>% select(ID,Description, NES, p.adjust) %>% slice_min(NES, n=5) %>% arrange(dplyr::desc(NES)))
gsea_nes$group <- "EpCAM + vs -"
celltypetile <- ggplot(gsea_nes, aes(group, ID, fill= NES)) + 
  geom_tile() +
  scale_fill_gradient2(low="blue",mid = "white", high="red", name = "NES", limits = c(-3,3)) + 
  geom_text(aes(label=round(NES, 2) )) +
  theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
  theme(panel.border = element_blank())+ ylab("") + xlab("") +
  scale_y_discrete(limits = rev(gsea_nes$ID))
celltypetile




#4 curated sets


gsea_nes <- gse_curatedsets@result %>% select(ID, Description, NES, p.adjust) %>% slice_max(NES, n=5) %>% arrange(dplyr::desc(NES))
gsea_nes <- rbind(gsea_nes, gse_curatedsets@result %>% select(ID,Description, NES, p.adjust) %>% slice_min(NES, n=5) %>% arrange(dplyr::desc(NES)))
gsea_nes$group <- "EpCAM + vs -"
curatedtiles <- ggplot(gsea_nes, aes(group, ID, fill= NES)) + 
  geom_tile() +
  ggplot2::ggtitle("C2 Curated Gene Sets") +
  scale_fill_gradient2(low="blue",mid = "white", high="red", name = "NES", limits = c(-3,3)) + 
  geom_text(aes(label=round(NES, 2) )) +
  theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
  theme(panel.border = element_blank())+ ylab("") + xlab("") +
  scale_y_discrete(limits = rev(gsea_nes$ID))
curatedtiles




# plot in grid
gl <- list(hallmarktile, curatedtiles)#, go_tile, oncotile)
library(gridExtra)

pdf("figure/gsea.pdf", width = 7, height =6)
grid.arrange(
  grobs = gl,
  widths = c(0.08, 0.92),
  layout_matrix = rbind(c(NA, 1),
                        c(2, 2))
)
dev.off()
