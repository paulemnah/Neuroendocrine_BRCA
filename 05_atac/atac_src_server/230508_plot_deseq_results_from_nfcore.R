
.libPaths("/omics/groups/OE0285/internal/p674e/Rlibs/")

library(DESeq2)
library(tidyverse)
library(data.table)

# 1: merged libraries
#load('/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/bwa/merged_library/macs2/broad_peak/consensus/deseq2/consensus_peaks.mLb.clN.dds.RData')
# 2: merged replicates
load('/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/bwa/merged_replicate/macs2/broad_peak/consensus/deseq2/consensus_peaks.mRp.clN.dds.RData')









# obtain normalised counts and metadata
rld <- rlog(dds, blind = FALSE)

metadata <- data.frame(Culture = colData(dds)$Group1,
                       Replicate = colData(dds)$Group2)
metadata$Culture = gsub("culture", "Culture ",metadata$Culture)
metadata$Culture = gsub("01", "+/+",metadata$Culture)
metadata$Culture = gsub("02", "+/-",metadata$Culture)
metadata$Culture = gsub("03", "-/-",metadata$Culture)
metadata$Culture = factor(metadata$Culture, levels = c('Culture +/+', 'Culture +/-', 'Culture -/-'),ordered = F)

# calculate principal components
pcs <- prcomp(t(assay(rld)))

# plot
library(ggplot2)
ggplot(metadata, aes(x = pcs$x[,1], y = pcs$x[,2], color = Culture)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", round(pcs$sdev[1] / sum(pcs$sdev) * 100), "% variance")) +
  ylab(paste0("PC2: ", round(pcs$sdev[2] / sum(pcs$sdev) * 100), "% variance")) +
  ggtitle("ATAC-seq PCA Plot") +
  theme_bw() +
  scale_colour_manual(values = c('#808080', '#FC9898', '#FC6666')) +
  theme(legend.position="bottom") + 
  theme(legend.key.size = unit(0.3, 'cm'), #change legend key size
        legend.key.height = unit(0.3, 'cm'), #change legend key height
        legend.key.width = unit(0.3, 'cm'), #change legend key width
        legend.title = element_text(size=8), #change legend title font size
        legend.text = element_text(size=6)) +
  theme(legend.title = element_blank())

ggsave('atac_seq/data/plots/ATAC_PCA_plot.pdf', width = 4, height = 4, dpi = 600)




# distance matrix







avsd <- vst(dds, blind=FALSE)


avsdass = assay(avsd)
colnames(avsdass) <- c(rep(c("Culture -/-", "Culture +/+","Culture +/-"), each = 3))

# change column order
avsdass = avsdass[,c(4:9,1:3)]

asampleDists <- dist(t(avsdass))


library("RColorBrewer")
aDistMatrix <- as.matrix(asampleDists)

pdf("atac_seq/data/plots/ATAC_euclidean_distance.pdf", width = 3, height = 3)
pheatmap(aDistMatrix,
         cluster_rows = F, cluster_cols = F,
         clustering_distance_rows=asampleDists,
         clustering_distance_cols=asampleDists,
         color = colors)
dev.off()












# create a volcano plot of DE genes


annotations = fread('/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/bwa/merged_replicate/macs2/broad_peak/consensus/consensus_peaks.mRp.clN.annotatePeaks.txt')
rowData(dds) = annotations


## build the plot
# create a dataframe with the log2 fold changes and p-values
names(colData(dds)) = c('sample', 'Culture', 'Replicate', 'sizeFactor')
dds$Culture = factor(dds$Culture, levels = c('culture01','culture02','culture03'))
#colData(dds)$Culture = metadata$Culture
#colData(dds)$type = ifelse(colData(dds)$Culture %like% '\\+\\+', 'epithelial', 'neuroendocrine')
#colData(dds)$type = as.factor(colData(dds)$type)
design(dds) <- formula(~ Culture)

# run DESeq
dds = DESeq(dds)
resultsNames(dds)
res <- results(dds, name = 'Culture_culture03_vs_culture01', saveCols = 'Gene.Name')
res_df <- data.frame(log2FC = res$log2FoldChange, pvalue = res$pvalue, Gene.Name = res$Gene.Name)
res_df$color = 'black'
res_df$logp = -log10(res_df$pvalue)

# label genes of interest
highlight_genes <- c("ERBB2", "MYCN")
highlight_data <- res_df %>% filter(Gene.Name %in% highlight_genes)

sig_level = 0.05
p <- ggplot(res_df, aes(x=log2FC, y=logp)) +
  geom_point(alpha=0.5, size=1, color="black") +
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=14),
        legend.position="none") +
  labs(x="Log2 Fold Change", y="-Log10 p-value", title="Volcano Plot") +
  geom_hline(yintercept=-log10(sig_level), linetype="dashed", alpha=0.5, linewidth=0.8)

# highlight MYCN, ERBB2, and EPCAM with different colors
highlight_data$color <- ifelse(highlight_data$Gene.Name == "MYCN", "blue",
                                ifelse(highlight_data$Gene.Name == "ERBB2", "red",
                                       ifelse(highlight_data$Gene.Name == "EPCAM", "green", "black")))


p + geom_point(data=highlight_data, aes(color=color), alpha=0.8, size=3) + theme(legend.position = 'bottom')



# 3 plot the coverage at the loci of interest



fcounts = fread('/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/bwa/merged_replicate/macs2/broad_peak/consensus/consensus_peaks.mRp.clN.featureCounts.txt')

library(ggplot2)

# Extract coverage data for a gene of interest



erbb2_data <- fcounts %>%
  filter(Chr == 'chr17', Start >= 39688094, End <= 39728658) %>%
  pivot_longer(cols = starts_with("culture"),
               names_to = c("Culture", ".value"),
               names_pattern = "(culture\\d+)_(REP\\d+)") %>%
  mutate(pos = (Start + End) / 2) %>% 
  mutate(coverage = (REP1 + REP2 + REP3)/3) %>%
  dplyr::select(pos, Start, End, Culture, coverage)

# The resulting data frame coverage_data_long contains the mean coverage depth for each genomic position across the replicates.

# Create a line plot of coverage for each sample
ggplot(erbb2_data, aes(x = pos, y = coverage)) +
  #geom_segment(aes(x = Start, xend = End, y = coverage, yend = coverage, color = Culture), size = 1) +
  geom_line(aes(x = pos, y = coverage,color = Culture))+
  #facet_wrap(~ Culture, scales = "free_y", nrow = 3) +
  xlab("Genomic Position") +
  ylab("Coverage Depth") +
  ggtitle("Coverage for Each Sample")





# plot bigwig instead

#BiocManager::install("wiggleplotr")

library("wiggleplotr")
library("GenomicRanges")
library("GenomicFeatures")
library("biomaRt")
library("dplyr")

files = list.files('/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/bwa/merged_replicate/bigwig', pattern='bigWig', full.names = T)
files
track_data = data.frame(sample_id = c('Culture ++', 'Culture +-', 'Culture --'), track_id = rep('ERBB2', 3),scaling_factor = c(0.0073178, 0.00588461, 0.00696543), bigWig = files)

# download genome annotations (exoxns and transcripts from ensembl)
Sys.setenv(http_proxy='http://www-int.dkfz-heidelberg.de:80')
Sys.setenv(https_proxy='http://www-int.dkfz-heidelberg.de:80')

txdbmnah = makeTxDbFromBiomart()
txdb = makeTxDbFromBiomart(biomart = "ENSEMBL_MART_ENSEMBL", 
                           dataset = "hsapiens_gene_ensembl", host="https://www.ensembl.org")



# retrieve the exons and coding seuqences from downloaded txdb

exons = exonsBy(txdb, by = "tx", use.names = TRUE)
cdss = cdsBy(txdb, by = "tx", use.names = TRUE)


# retreive the transcript annotations as well
ensembl_mart = useMart("ENSEMBL_MART_ENSEMBL")
ensembl_dataset = useDataset("hsapiens_gene_ensembl",mart=ensembl_mart)

attributes = listAttributes(ensembl_dataset)
head(attributes)
selected_attributes = c("ensembl_transcript_id_version", "ensembl_gene_id", 
                        "external_gene_name", "strand", 
                        "gene_biotype", "transcript_biotype")
transcript_metadata = getBM(attributes = selected_attributes, mart = ensembl_dataset)
#rename the columns
transcript_metadata = dplyr::rename(transcript_metadata, 
                     transcript_id = ensembl_transcript_id_version, 
                     gene_id = ensembl_gene_id, 
                     gene_name = external_gene_name)
head(transcript_metadata)




#names(exons) = gsub('\\..*$','', names(exons))
#names(cdss)= gsub('\\..*$','', names(cdss))


#plot selected transcripts
#selected_transcripts = transcript_metadata %>%
#  dplyr::filter(gene_name == "ERBB2", transcript_biotype == "protein_coding")


canonical_erbb2 = 'ENST00000269571.10'

erbb2_tx = transcript_metadata[transcript_metadata$transcript_id %like% canonical_erbb2,]
erbb2_exons = exons[canonical_erbb2]
erbb2_cdss = cdss[canonical_erbb2]


plotTranscripts(erbb2_exons, erbb2_cdss, 
                transcript_metadata, rescale_introns = TRUE)



# create the coverage plot
p =plotCoverage(erbb2_exons, erbb2_cdss, 
             transcript_metadata, track_data,
             heights = c(2,1), fill_palette = getGenotypePalette(), coverage_type = "line",
             connect_exons = FALSE, transcript_label = FALSE, rescale_introns = FALSE, flanking_length = c(50,50))
p
