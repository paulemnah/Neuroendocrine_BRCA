# upset plot


setwd("/Users/Paul/Documents/03_Bioinformatics/IBC1058/Genomics")
#BiocManager::install("GenVisR")
library(GenVisR)
library(data.table)
library(ggplot2)
library(stringr)
library(ComplexHeatmap)
library(tidyverse)

# list vcf files
vcfs <- list.files("./vcfs/Functional/", pattern = "*VAF.vcf", full.names = T)
#initialise a list and assign correct name
varslst <- as.list(1:length(vcfs))
names(varslst) <- gsub(".*-derived-|-01_buffy-coat1-01_somatic_functional.*|N9SB5N_|_conf_8_to_10.vcf", "", basename(vcfs))

# read in data
for (i in 1:length(vcfs)){
  varslst[[i]] <- fread(vcfs[i], select = c("GENE", "#CHROM",	"POS",	'REF',	'ALT', "EXONIC_CLASSIFICATION", "TumorVariantFrequency(TVF)"), check.names = T )
}

# merge snv and indel data for each sample
varslst_merged <- list()
i = 1
for (n in unique(names(varslst))) {
  
  varslst_merged[[n]] <- rbind(varslst[[i]], varslst[[i+1]])
  i = i + 2
}

rm(varslst)

#names(varslst_merged) = c("Culture ++", 'Culture +-', 'Culture --', 'Tumor 1', 'Tumor 2')
names(varslst_merged) = c("Culture +/+", 'Culture +/-', 'Culture -/-', 'Tumor E', 'Tumor N')

# add a column for sample name and unique alteration identifier
for (i in 1:length(varslst_merged)) {
  varslst_merged[[i]]$sample <- names(varslst_merged)[i]
}

for (i in 1:length(varslst_merged)) {
  varslst_merged[[i]][,id := paste(GENE, X.CHROM, POS, REF, ALT, sep="_")]
}

#keep only id column
upsetlst = lapply(varslst_merged, function(x){dplyr::select(x, id)})
upsetlst = lapply(upsetlst, function(x){x$id})


m1 = make_comb_mat(upsetlst)
m1

m1

usp = UpSet(m1, set_order =  c('Tumor E',  "Culture +/+",'Tumor N', 'Culture +/-', 'Culture -/-'))
#usp = UpSet(m1)
usp
pdf("figure/230217_upsetplot_mutations.pdf", width = 6, height = 6)
usp
dev.off()
