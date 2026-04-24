setwd('~/pshome/IBC1058/')
.libPaths('~/pshome/Rlibs/4.2/')
# compare motif ranks in hyper and hypo accessible regions, to get a waterfall plot like https://www.science.org/doi/10.1126/science.aat5749 fig4e
library(tidyverse)
library(data.table)

options(scipen = 0)

hypo = fread('atac_seq/data/out/homer_hypoaccessible/knownResults.txt',header = T) %>% as_tibble()
hyper = fread('atac_seq/data/out/homer/knownResults.txt',header = T) %>% as_tibble()

hypo

x = hypo$`Log P-value`
all(x == cummax(x))
x = hyper$`Log P-value`
all(x == cummax(x))

hypo = hypo[!duplicated(hypo$`Motif Name`),]
hypo$hyporank = 1:nrow(hypo)

#hypo$accessibility = 'hypo'
hyper = hyper[!duplicated(hyper$`Motif Name`),]
hyper$hyperrank = 1:nrow(hyper)
#hyper$accessibility = 'hyper'

mergedf = full_join(hypo, hyper, by = 'Motif Name')

mergedf$rankdiff = mergedf$hyporank - mergedf$hyperrank

mergedf = arrange(mergedf, desc(rankdiff))
mergedf$rankdiff[1:10]
mergedf$shortname = gsub('\\(.*', '', mergedf$`Motif Name`)
mergedf$motif_number = 1:nrow(mergedf) 

write.table(mergedf, file = "atac_seq/data/out/homer_motfis_rank_table.tsv", sep = "\t")


library(ggplot2)
library(ggrepel)
library(ggpubr)

mergedf[grepl('Neurod1', x = mergedf$`Motif Name`, ignore.case = T),] %>% as.data.frame() # just to see where NeuroD1 is

ggplot(mergedf, aes(x = motif_number, y = rankdiff, label = shortname)) + geom_point() +
  geom_text_repel(aes(label=ifelse(hyperrank<20|rankdiff>300|hyporank<20,as.character(shortname),'')), max.overlaps = 100) + 
  ggpubr::theme_pubclean() + xlab('Motif Number') + ylab('Motif Rank Difference')

ggsave(filename = 'atac_seq/data/plots/homer_rankdiff.pdf', dpi = 600, width = 7, height = 6)


