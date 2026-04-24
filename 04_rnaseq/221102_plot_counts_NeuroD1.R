

library(tidyverse)
library(data.table)

files <- list.files("./raw_counts", full.names = T)

tpm <- lapply(files, fread, select = c("gene_id", "name", "TPM"))
tpm <- tpm %>% reduce(left_join, by = c("gene_id","name") )
colnames(tpm)[3:ncol(tpm)] <- gsub("./raw_counts/|patient-derived-|-0.*_K26K-N9SB5N.fpkm_tpm.featureCounts.tsv", "", x = files)
write_csv(tpm, file = 'tpm_table_1058.csv')

raw_counts = lapply(files, fread, select = c("gene_id", "name", "num_reads"))
raw_counts <- raw_counts %>% reduce(left_join, by = c("gene_id","name") )
colnames(raw_counts)[3:ncol(raw_counts)] <- gsub("./raw_counts/|patient-derived-|-0.*_K26K-N9SB5N.fpkm_tpm.featureCounts.tsv", "", x = files)
write_csv(raw_counts, file = 'raw_counts_table_1058.csv')


# filter for genes of interest
gene_interest = "KDM6A"
tpm <- tpm %>% filter(name %in% gene_interest)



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

ggsave("./figure/KDM6A_RNA_counts.pdf", width = 5, height = 5)






##### protein

protraw <- "./proteomics_tasneem/20220301_proteomics_rawdata.csv"

prot_interest = "KDM6A"


intensities <- fread(protraw) %>% select(matches("Gene_names") | starts_with("IBC1058"))
colSums(intensities[,2:ncol(intensities)],na.rm = T)/1000000
#intensities <- intensities %>% filter(Gene_names == "ERBB2"| Gene_names == "MYCN" | Gene_names == "EPCAM"| Gene_names == 'FGFR1' | Gene_names == 'MYC')#| Gene_names == "HIST1H1B")
intensities_filt <- intensities %>% filter(Gene_names %in% prot_interest)

missing = data.frame(matrix(NA, nrow = length(prot_interest), ncol = ncol(intensities_filt)))
names(missing) = names(intensities_filt)
missing$Gene_names = prot_interest
missing = missing[-which(missing$Gene_names %in% intensities$Gene_names),]

intensities_filt = rbind(intensities_filt, missing)

colnames(intensities_filt)[2:ncol(intensities_filt)] <- rep(c("Culture +/+","Culture +/-","Culture -/-"), each= 3)




intensities_filt <- melt(setDT(intensities_filt), id.vars = c("Gene_names"), variable.name = "Culture")

intensities_filt$colour = NA
for(i in 1:nrow(intensities_filt)){
  if(intensities_filt$Culture[i] == 'Culture +/+'){intensities_filt$colour[i] = '#808080'
  } else if(intensities_filt$Culture[i] == 'Culture +/-'){intensities_filt$colour[i] = '#FC9898'
  }else if(intensities_filt$Culture[i] == 'Culture -/-'){intensities_filt$colour[i] = '#FC6666'
  }else if(intensities_filt$Culture[i] == 'Tumor E'){intensities_filt$colour[i] = '#191919'
  }else if(intensities_filt$Culture[i] == 'Tumor N'){intensities_filt$colour[i] = '#FB0207'
  }}
intensities_filt


#g2 <- ggplot(intensities_filt, aes(x = Culture, y = value)) + facet_grid(cols = vars(Gene_names))  + geom_boxplot() + geom_jitter()  + ylab("Intensity") + xlab("") + ggtitle("Protein") + theme(axis.text.x = element_text(angle = 90))
g2 <- ggplot(intensities_filt, aes(x = Culture, y = value, colour = colour)) + 
  facet_grid(cols = vars(Gene_names))  + geom_boxplot() + geom_jitter() + ylim(c(0,NA)) +
  theme_pubclean() +
  ylab("Intensity") + xlab("") + ggtitle("Protein") + theme(axis.text.x = element_text(angle = 90, vjust = 0.5)) + 
  scale_colour_identity()
g2
ggsave("./figure/KDM6A_protein_intensities.pdf", width = 5, height = 5)

ggpubr::ggarrange(g,g2)
ggsave("./figure/Supp5B2_KDM6A_expression_protein.pdf", width = 5, height = 5)


