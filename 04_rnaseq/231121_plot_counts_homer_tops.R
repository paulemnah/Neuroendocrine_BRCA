

library(tidyverse)
library(data.table)
library(ggpubr)

files <- list.files("./raw_counts", full.names = T)

tpm <- lapply(files, fread, select = c("gene_id", "name", "TPM"))


tpm <- tpm %>% reduce(left_join, by = c("gene_id","name") )


# filter for genes of interest
homer_top_genes = c("TWIST1","TWIST2","DLX3","DLX5","ZBTB18","LHX1","DLX1","NEUROG2","NEUROD1")
tpm <- tpm %>% filter(name %in% homer_top_genes)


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

g <- ggplot(tpm, aes(x = Culture, y = value, colour = colour)) + 
  facet_grid(cols = vars(name))  + geom_boxplot() + geom_jitter() + 
  theme_pubclean() +
  ylab("TPM") + xlab("") + ggtitle("RNA") + theme(axis.text.x = element_text(angle = 90, vjust = 0.5)) + 
  scale_colour_identity()
g

ggsave("./figure/Supp4_Homer_top_genes_RNA_counts.pdf", width = 8, height = 5)






##### protein

protraw <- "./proteomics_tasneem/20220301_proteomics_rawdata.csv"

homer_top_proteins = c("Twist1","Twist2","Dlx3","Dlx5","ZBTB18","Lhx1","Dlx1","NeuroG2", "NeuroD1","NEUROD1")


tpm <- fread(protraw) %>% select(matches("Gene_names") | starts_with("IBC1058"))
colSums(tpm[,2:ncol(tpm)],na.rm = T)/1000000
#tpm <- tpm %>% filter(Gene_names == "ERBB2"| Gene_names == "MYCN" | Gene_names == "EPCAM"| Gene_names == 'FGFR1' | Gene_names == 'MYC')#| Gene_names == "HIST1H1B")
tpm_filt <- tpm %>% filter(Gene_names %in% homer_top_genes)

missing = data.frame(matrix(NA, nrow = length(homer_top_genes), ncol = ncol(tpm_filt)))
names(missing) = names(tpm_filt)
missing$Gene_names = homer_top_genes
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


#g2 <- ggplot(tpm_filt, aes(x = Culture, y = value)) + facet_grid(cols = vars(Gene_names))  + geom_boxplot() + geom_jitter()  + ylab("Intensity") + xlab("") + ggtitle("Protein") + theme(axis.text.x = element_text(angle = 90))
g2 <- ggplot(tpm_filt, aes(x = Culture, y = value, colour = colour)) + 
  facet_grid(cols = vars(Gene_names))  + geom_boxplot() + geom_jitter() + ylim(c(0,NA)) +
  theme_pubclean() +
  ylab("Intensity") + xlab("") + ggtitle("Protein") + theme(axis.text.x = element_text(angle = 90, vjust = 0.5)) + 
  scale_colour_identity()
g2



ggsave("./figure/Supp4_Homer_top_genes_protein_intensities.pdf", width = 8, height = 5)

ggpubr::ggarrange(g,g2, nrow = 2)
ggsave("./figure/Supp4_Homer_top_genes_RNA_protein.pdf", width = 8, height = 10)


