#!/usr/bin/env Rscript

library(tidyverse)
library(data.table)
library(ggpubr)

files <- list.files("data/05_rna_proteome/raw_counts", full.names = T)

tpm <- lapply(files, fread, select = c("gene_id", "name", "TPM"))


tpm <- tpm %>% purrr::reduce(left_join, by = c("gene_id","name") )


genes_interest <- c("TP53","RB1","MYC","PTEN","CTNNB1","APC","AXIN1","AXIN2","RNF43","ZNRF3")
#genes_interest <- c("FGFR1", "FGFR2", "FGFR3", "FGFR4" )
tpm <- tpm %>% filter(name %in% genes_interest)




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
my_comparisons = list(c("Tumor E","Tumor N"), c("Culture +/+", "Culture +/-"), c("Culture +/+", "Culture -/-"), c("Culture +/-", "Culture -/-"))
g <- ggplot(tpm, aes(x = Culture, y = value, colour = colour)) + 
  facet_grid(cols = vars(name)) +
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(width = 0.2, size = 1.8) + 
  theme_pubclean() +
  ylab("TPM") + xlab("") + ggtitle("RNA") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5)) + 
  scale_colour_identity() +
  # overall test (Kruskal–Wallis across groups)
  #stat_compare_means(method = "kruskal.test", label.y = max(tpm$value, na.rm=TRUE)*1.2) +
  # pairwise comparisons (Ep vs NE specifically)
  stat_compare_means(
    comparisons = my_comparisons,
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = F
  )

g

# ggsave("./figure/Supp5A_her2_mycn_epcam_expression_rna_coloured.pdf", width = 5, height = 5)
#or
# ggsave("./figure/Supp5x_KMT2A_expression_rna_coloured.pdf", width = 5, height = 5)






##### protein

protraw <- "./data/05_rna_proteome/20220301_proteomics_rawdata.csv"

tpm <- fread(protraw) %>% dplyr::select(matches("Gene_names") | starts_with("IBC1058"))
colSums(tpm[,2:ncol(tpm)],na.rm = T)/1000000

#either one here too
genes_of_interest = genes_interest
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


#g2 <- ggplot(tpm_filt, aes(x = Culture, y = value)) + facet_grid(cols = vars(Gene_names))  + geom_boxplot() + geom_jitter()  + ylab("Intensity") + xlab("") + ggtitle("Protein") + theme(axis.text.x = element_text(angle = 90))
my_comparisons = list(c("Culture +/+", "Culture +/-"), c("Culture +/+", "Culture -/-"), c("Culture +/-", "Culture -/-"))
g2 <- ggplot(tpm_filt, aes(x = Culture, y = value, colour = colour)) + 
  facet_grid(cols = vars(Gene_names)) +
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(width = 0.2, size = 1.8) + 
  theme_pubclean() +
  ylab("Intensity") + xlab("") + ggtitle("Protein") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5)) + 
  scale_colour_identity() +
  #stat_compare_means(method = "kruskal.test", label.y = max(tpm_filt$value, na.rm=TRUE)*1.2) +
  stat_compare_means(
    comparisons = my_comparisons,
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = FALSE
  )

g2
#ggsave(g2, "data/revisions/RNA/drivers_protein_boxplots.pdf", width = 5, height = 5)

# combine plots and save
g_comb = ggpubr::ggarrange(g,g2, ncol = 1)
g_comb
ggsave(plot = g_comb, "data/revisions/RNA/driver_boxplots.pdf", width = 8, height = 8)






