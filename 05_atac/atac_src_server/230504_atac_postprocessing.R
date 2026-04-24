
.libPaths("/omics/groups/OE0285/internal/p674e/Rlibs/")

#assign(".lib.loc", "/omics/groups/OE0285/internal/p674e/Rlibs/", envir = environment(.libPaths))
.libPaths()


library(DiffBind)
samplesheet = read.csv("atac_seq/src/230505_DiffBind_samplesheet.csv")

dba_obj = dba.analyze(samplesheet)

dba.show(dba_obj,bContrasts=TRUE)

# plot binding profiles
dba.plotProfile(dba_obj)

# plot correlation heatmap
plot(dba_obj)

# get report for differentially bound sites
dba_obj.DB = dba.report(dba_obj)


p = dba.plotVolcano(dba_obj, bLabels = T)


# annotate peaks with genes
# helper functions from https://support.bioconductor.org/p/67118/
geneRanges <- 
  function(db, column="ENTREZID"){
    g <- genes(db, columns=column)
    col <- mcols(g)[[column]]
    genes <- granges(g)[rep(seq_along(g), elementNROWS(col))]
    mcols(genes)[[column]] <- as.character(unlist(col))
    genes
  }

splitColumnByOverlap <-
  function(query, subject, column="ENTREZID", ...) {
    olaps <- findOverlaps(query, subject, ...)
    f1 <- factor(subjectHits(olaps),
                 levels=seq_len(subjectLength(olaps)))
    splitAsList(mcols(query)[[column]][queryHits(olaps)], f1)
  }

library(GenomicRanges)
library(Homo.sapiens)

# prepare genomic coordinates of human genes
gns = geneRanges(Homo.sapiens, column="SYMBOL")
gns

# find overlapping regions of genes and peaks
symInCnv = splitColumnByOverlap(gns, dba_obj.DB, "SYMBOL")

library(data.table)
library(tidyverse)

# find which field contains ERBB2
for(i in 1:length(symInCnv)){
  if("ERBB2" %in% symInCnv[[i]]){print(i)}
} 
symInCnv[[34153]]
dba_obj.DB[34153]

#genesallpeaks = character()
#for(i in 1:length(symInCnv)){genesallpeaks = ifelse(length(symInCnv[[i]] == 0, NA, symInCnv[[i]])}

# create a sub-df with only entries where the overlapping gene is annotated
dba_obj.DB$gene = symInCnv
dba_obj.DB_genes = dba_obj.DB %>% as.data.frame()
dba_obj.DB_genes$gene = unname(dba_obj.DB_genes$gene) %>% as.character()
dba_obj.DB_genes = dba_obj.DB_genes %>% filter(gene != "character(0)")
dba_obj.DB_genes$gene = gsub('c|\\(|\\)|, NA', '', dba_obj.DB_genes$gene)


# create a labelled volcano plot

# Add a column for the negative log10 of the p-value
data = dba_obj.DB_genes %>% select(Fold, p.value, gene)
data$logp <- -log10(data$p.value)

# Add a column for the negative log2 of the fold change
data$logfc <- data$Fold

# Set the significance level for the p-value
sig_level <- 0.05

# Create a new column for significant genes
data$sig <- ifelse(data$p.value < sig_level, "Significant", "Not Significant")

# Set the plot theme
theme_set(theme_bw())

# Create the plot
p <- ggplot(data, aes(x=logfc, y=logp)) +
  geom_point(alpha=0.5, size=1, color="black") +
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=14),
        legend.position="none") +
  labs(x="Log2 Fold Change", y="-Log10 p-value", title="Volcano Plot") +
  geom_hline(yintercept=-log10(sig_level), linetype="dashed", alpha=0.5, size=0.8)

# Highlight ERBB2, EPCAM, and NCAM1 in red and label them
highlight_genes <- c("ERBB2", "MYCN")
highlight_data <- data %>% filter(gene %like% highlight_genes)
p + geom_point(data=highlight_data, aes(color=gene), alpha=0.8, size=3) +
  geom_text(data=highlight_data, aes(label=gene, x=logfc, y=logp), size=3.5, 
            color="red", hjust=-0.2, vjust=0.5)




