
.libPaths("/Users/paulSK/Documents/03_Bioinformatics/Rlibs/4.3")
setwd("/Users/paulSK/Documents/03_Bioinformatics/IBC1058/IBC1058_RNAseq_results")
# install.packages(c("tidyverse","data.table", "ggpubr"))
library(tidyverse)
library(data.table)
library(ggpubr)

files <- list.files("./raw_counts", full.names = T)

tpm <- lapply(files, fread, select = c("gene_id", "name", "TPM"))


tpm <- tpm %>% reduce(left_join, by = c("gene_id","name") )

# do only one here
tpm <- tpm %>% filter(name == "CDK4"| name == "CDK6")
# tpm <- tpm %>% filter(name == "MYC"| name == "MYCN")
# tpm <- tpm %>% filter(name == 'NEUROD1')
# tpm <- tpm %>% filter(name == 'KMT2A')
# tpm <- tpm %>% filter(name == 'BCL2')



colnames(tpm)[3:ncol(tpm)] <- gsub("./raw_counts/|patient-derived-|-0.*_K26K-N9SB5N.fpkm_tpm.featureCounts.tsv", "", x = files)


#colnames(tpm) <- gsub("\\..*|TPM_", "", colnames(tpm))


tpm <- melt(setDT(tpm), id.vars = c("gene_id","name"), variable.name = "Culture")

levels(tpm$Culture) = c("Culture +/+", 'Culture +/-', 'Culture -/-', 'Tumor E', 'Tumor N')
tpm$Culture = forcats::fct_relevel(tpm$Culture, 'Tumor E', 'Tumor N', after = 0)
tpm$colour = NA
for(i in 1:nrow(tpm)){
  if(tpm$Culture[i] == 'Culture +/+'){tpm$colour[i] = '#808080'
} else if(tpm$Culture[i] == 'Culture +/-'){tpm$colour[i] = '#FC9898'
}else if(tpm$Culture[i] == 'Culture -/-'){tpm$colour[i] = '#FC6666'
}else if(tpm$Culture[i] == 'Tumor E'){tpm$colour[i] = '#191919'
}else if(tpm$Culture[i] == 'Tumor N'){tpm$colour[i] = '#FB0207'
}}
tpm


my_comparisons <- list( c("Culture +/+", "Culture +/-"), c("Culture +/+", "Culture -/-"), c("Culture +/-", "Culture -/-") )
#g2 <- ggplot(tpm_filt, aes(x = Culture, y = value)) + facet_grid(cols = vars(Gene_names))  + geom_boxplot() + geom_jitter()  + ylab("Intensity") + xlab("") + ggtitle("Protein") + theme(axis.text.x = element_text(angle = 90))
g <- ggplot(tpm, aes(x = Culture, y = value, colour = colour)) + 
  facet_grid(cols = vars(name))  + geom_boxplot() + geom_jitter() + 
  theme_pubclean() +
  ylab("TPM") + xlab("") + ggtitle("RNA") + theme(axis.text.x = element_text(angle = 90, vjust = 0.5)) + 
  scale_colour_identity() +
  #stat_compare_means(ref.group = "Culture +/+", method = "t.test",paired = T, label = "p.signif")
  stat_compare_means(comparisons = my_comparisons, method = "t.test",paired = F, label = "p.signif")

g

g <- ggplot(tpm, aes(x = Culture, y = value, colour = colour)) + 
  facet_grid(cols = vars(name))  + geom_boxplot() + geom_jitter() + 
 theme_pubclean() +
  ylab("TPM") + xlab("") + ggtitle("RNA") + theme(axis.text.x = element_text(angle = 90, vjust = 0.5)) + 
  scale_colour_identity()
g

# ggsave("./figure/Supp5A_her2_mycn_epcam_expression_rna_coloured.pdf", width = 5, height = 5)
#or
# ggsave("./figure/Supp5x_KMT2A_expression_rna_coloured.pdf", width = 5, height = 5)






##### protein

protraw <- "./proteomics_tasneem/20220301_proteomics_rawdata.csv"

tpm <- fread(protraw) %>% select(matches("Gene_names") | starts_with("IBC1058"))
colSums(tpm[,2:ncol(tpm)],na.rm = T)/1000000

#just one here too
genes_of_interest = c('CDK4','CDK6')

#tpm_filt <- tpm %>% filter(Gene_names == "ERBB2"| Gene_names == "MYCN" | Gene_names == "EPCAM")#| Gene_names == "HIST1H1B")
#tpm_filt <- tpm %>% filter(Gene_names == "BCL2")
tpm_filt <- tpm %>% filter(Gene_names %in% genes_of_interest)

missing = data.frame(matrix(NA, nrow = length(genes_of_interest), ncol = ncol(tpm_filt)))
names(missing) = names(tpm_filt)
missing$Gene_names = genes_of_interest
missing = missing[-which(missing$Gene_names %in% tpm$Gene_names),]

tpm_filt = rbind(tpm_filt, missing)


colnames(tpm_filt)[2:ncol(tpm_filt)] <- rep(c("Culture +/+","Culture +/-","Culture -/-"), each= 3)




tpm_filt <- melt(setDT(tpm_filt), id.vars = c("Gene_names"), variable.name = "Culture")

tpm_filt$colour = NA
for(i in 1:nrow(tpm_filt)){
  if(tpm_filt$Culture[i] == 'Culture +/+'){tpm_filt$colour[i] = '#808080'
  } else if(tpm_filt$Culture[i] == 'Culture +/-'){tpm_filt$colour[i] = '#FC9898'
  }else if(tpm_filt$Culture[i] == 'Culture -/-'){tpm_filt$colour[i] = '#FC6666'
  }else if(tpm_filt$Culture[i] == 'Tumor E'){tpm_filt$colour[i] = '#191919'
  }else if(tpm_filt$Culture[i] == 'Tumor N'){tpm_filt$colour[i] = '#FB0207'
  }}
tpm_filt

my_comparisons <- list( c("Culture +/+", "Culture +/-"), c("Culture +/+", "Culture -/-"), c("Culture +/-", "Culture -/-") )
#g2 <- ggplot(tpm_filt, aes(x = Culture, y = value)) + facet_grid(cols = vars(Gene_names))  + geom_boxplot() + geom_jitter()  + ylab("Intensity") + xlab("") + ggtitle("Protein") + theme(axis.text.x = element_text(angle = 90))
g2 <- ggplot(tpm_filt, aes(x = Culture, y = value, colour = colour)) + 
  facet_grid(cols = vars(Gene_names))  + geom_boxplot() + geom_jitter() + 
  theme_pubclean() +
  ylab("Intensity") + xlab("") + ggtitle("Protein") + theme(axis.text.x = element_text(angle = 90, vjust = 0.5)) + 
  scale_colour_identity() + 
  #stat_compare_means(ref.group = "Culture +/+", method = "t.test",paired = T, label = "p.signif")
  stat_compare_means(comparisons = my_comparisons, method = "t.test",paired = F, label = "p.signif")

g2


# only for NEUROD1
ggpubr::ggarrange(g,g2)
ggsave(paste0("./figure/Supp5Bx_",paste(genes_of_interest,collapse = "_") ,"_rna_protein.pdf"), width = 5, height = 4)


