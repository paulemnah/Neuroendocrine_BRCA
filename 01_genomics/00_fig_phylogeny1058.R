# phylogenetic tree 
setwd("/Users/Paul/Documents/03_Bioinformatics/IBC1058/Genomics")
#BiocManager::install("GenVisR")
library(GenVisR)
library(data.table)
library(ggplot2)
library(stringr)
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
 
 # add a column for sample name and unique alteration identifier
 for (i in 1:length(varslst_merged)) {
   varslst_merged[[i]]$sample <- names(varslst_merged)[i]
 }

 for (i in 1:length(varslst_merged)) {
   varslst_merged[[i]][,id := paste(GENE, X.CHROM, POS, REF, ALT, sep="_")]
   
 }
 
 names(varslst_merged) = c("Culture +/+", 'Culture +/-', 'Culture -/-', 'Tumor E', 'Tumor N')
 
 # extract ID column and select unique mutations
 mutations <- character()
 for (i in 1:length(varslst_merged)) {
    mutations <- c(mutations, varslst_merged[[i]]$id)
 }
mutations <- unique(mutations) 


# create a matrix
mutations <- as.data.frame(mutations, row.names = mutations)
colnames(mutations) <- "id"


for (i in 1:length(varslst_merged)) {
  mutations <- varslst_merged[[i]] %>% 
      filter(id %in% mutations$id) %>% 
      select(id, TumorVariantFrequency.TVF.) %>%
      full_join(mutations, ., by = "id")
}
colnames(mutations) <- c("id", names(varslst_merged))

#replace NA with 0
mutations[is.na(mutations)] <- 0

# create matrix
mutmat <- as.matrix(mutations)
rownames(mutmat) <- mutmat[,1]
mutmat <- mutmat[,-1]



## add germline as an extra column of all blanks
germline <- numeric(nrow(mutmat))
mutmat <- cbind(mutmat, germline)


mutmat_m_t <- t(mutmat)

plot(hclust(dist(mutmat_m_t)))
mutmat_m_t_nogl <- mutmat_m_t[-6,]
dist_mat_nogl <- dist(mutmat_m_t_nogl)

dist_mat <- dist(mutmat_m_t)
pdf(file = "./figure/clusterdendrogram2.pdf", width = 4, height = 4)
plot(hclust(dist(mutmat_m_t)))
dev.off()

write.csv2(as.data.frame(as.matrix(dist_mat)), file = "./phylogeny/distancematrix.csv")
write.csv2(mutmat_m_t, file = "./phylogeny/snpunion_matrix.csv")

my_nj <- ape::nj(dist_mat)
my_nj_nogl <- ape::nj(dist_mat_nogl)

pdf(file = "./figure/phylogenytree.pdf", width = 15, height = 6 )
plot(my_nj, "unrooted", show.tip.label = T, rotate.tree = 120 )
dev.off()

pdf(file = "./figure/phylogenytree_no_germline.pdf", width = 11, height = 8 )
plot(my_nj_nogl, "unrooted", cex = 0.4 )
dev.off()

dev.new(width=2, height=1)
plot(my_nj, "unrooted", cex = 0.4, )




#### heatmap of mutations (not really necessary, done as oncoprint before, and more nicely)
library(data.table)
long_mutmat <- cbind(snps = rownames(mutmat), mutmat)
long_mutmat <- melt(setDT(as.data.frame(long_mutmat)), id.vars = "snps", variable.name = "sample")
library(ggplot2)
# tile graph 
#levels = c('P.8vs.P.2', 'P.9vs.P.2')

#binarise snps
long_mutmat$value <- sapply(long_mutmat$value, function(x){ if (x > 0.05){ x = "Mutated"} else {x = "wt"}})

gg <- ggplot(long_mutmat, aes(sample, snps, colour = value)) + 
  geom_tile() +
  scale_colour_manual(values = c("Mutated" = "red", "wt" = "white"), aesthetics = "colour") +
  # scale_fill_gradient(low="white", high="red", name = "VAF") + 
  theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) + 
  theme(panel.border = element_blank())+ ylab("") + xlab("") + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  theme(axis.text.y = element_blank())

pdf(file = "./test/tileplot.pdf", height = 80, width = 20)
gg
dev.off()


