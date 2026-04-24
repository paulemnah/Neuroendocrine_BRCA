
# create limma toptable for drug gsea
.libPaths("/Users/paulSK/Documents/03_Bioinformatics/Rlibs/4.3")

# Set working directory
setwd("/Users/paulSK/Documents/03_Bioinformatics/IBC1058/IBC1058_RNAseq_results")

# List all files matching the pattern in the 'raw_counts' directory
files <- list.files("raw_counts/", pattern = ".*culture.*featureCounts.tsv", full.names = TRUE)

# Function to read a sample and extract relevant columns
read_sample <- function(file) {
  # Extract the sample name from the file name
  sample_name <- sub("\\..*$", "", basename(file))
  
  # Read the data, focusing only on the necessary columns
  sample <- read.table(file, header = FALSE, sep = "\t", row.names = NULL)[, c(4, 9)]
  
  # Rename the count column to the sample name
  colnames(sample)[2] <- sample_name
  
  return(sample)
}

# Read and merge all samples into a single dataset
dataset <- Reduce(function(x, y) merge(x, y, by = "V4", sort = FALSE), lapply(files, read_sample))

# Rename the gene ID column
colnames(dataset)[1] <- "gene_id"

# (Optional) Add gene names by merging with the full table
 fulltable <- read.delim(files[1], header = TRUE, sep = "\t", row.names = NULL)
 dataset <- merge(dataset, fulltable[, c(4, 7)], by = "gene_id")

# Set the row names and remove the gene_id column
row.names(dataset) <- dataset$gene_id
dataset <- dataset[, -1]

#row.names(dataset) = make.names(dataset$name, unique = T)

# Clean up column names for further use
colnames(dataset) <- gsub("patient-derived-|_K26K-N9SB5N", "", colnames(dataset))

# Create coldata dataframe
coldata <- data.frame(
  row.names = colnames(dataset)[1:9],
  population = as.factor(gsub("raw_counts//|patient-derived-|-0.*_K26K-N9SB5N.fpkm_tpm.featureCounts.tsv", "", files)),
  replicate = as.factor(gsub("raw_counts//|patient-derived-culture.*-0|_K26K-N9SB5N.fpkm_tpm.featureCounts.tsv", "", files)),
  EpCAM = factor(rep(c("positive", "negative", "negative"), each = 3), levels = c('negative','positive'))
)

# Ensure the column order matches between coldata and dataset
cts <- dataset[, rownames(coldata)]

# Verify the order consistency
stopifnot(all(rownames(coldata) == colnames(cts)))

# Load DESeq2 and create DESeqDataSet
library("DESeq2")
dds <- DESeqDataSetFromMatrix(countData = cts, colData = coldata, design = ~ EpCAM)

# Return the DESeq2 dataset object
dds

# add gene names into row data
# 1. Extract the rowData from the DESeq2 object
row_data <- rowData(dds)

# 2. Add the gene names (assuming `gene_names` is a vector containing the gene names)
# Ensure the length of `gene_names` matches the number of rows in `row_data`
row_data$gene_name <- dataset$name

# 3. Update the rowData in the DESeq2 object
rowData(dds) <- row_data





save(dds, file = '240824-drug-target-gsea/1058-celllines-rna-deseq.Rdata')

# Load necessary libraries
library(limma)
library(edgeR)

# Convert the DESeq2 dataset to a DGEList for use in limma
dge <- DGEList(counts = counts(dds))

# Filter out lowly expressed genes (optional but recommended)
group <- coldata$EpCAM
keep <- filterByExpr(dge, group=group)
dge <- dge[keep, , keep.lib.sizes=FALSE]

# Normalise the data using TMM normalization
dge <- calcNormFactors(dge)

# Create a design matrix based on the experimental design
design <- model.matrix(~ coldata$EpCAM)

# Use voom to transform the DGEList object
v <- voom(dge, design)

# Fit the linear model
fit <- lmFit(v, design)

# Apply empirical Bayes smoothing to the standard errors
fit <- eBayes(fit)

# Create a top table with the most significant genes
topTable <- topTable(fit, coef=2, adjust="BH", sort.by="P", number = Inf)

# View the top results
head(topTable)

# save the topTable as csv for use with the drug gsea tool
write.csv(topTable, file = '240824-drug-target-gsea/toptable_1058_epcam.csv', quote = F, row.names = T)



# make EpCAM+ the reference level

# make 'group' the factor variable
group <- factor(coldata$EpCAM, levels = c("positive", "negative"))

# Create a design matrix based on the experimental design
design <- model.matrix(~ group)

# Use voom to transform the DGEList object
v <- voom(dge, design)

# Fit the linear model
fit <- lmFit(v, design)

# Apply empirical Bayes smoothing to the standard errors
fit <- eBayes(fit)

# Create a top table with the most significant genes
topTable <- topTable(fit, coef=2, adjust="BH", sort.by="P", number = Inf)

# View the top results
head(topTable)

#validate
topTable %>% filter(grepl("EPCAM", row.names(topTable)))
topTable %>% filter(grepl("ERBB2", row.names(topTable)))
topTable %>% filter(grepl("SYP", row.names(topTable)))



# save the topTable as csv for use with the drug gsea tool
write.csv(topTable, file = '240824-drug-target-gsea/toptable_1058_neuroendocrine.csv', quote = F, row.names = T)
