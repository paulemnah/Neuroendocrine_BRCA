.libPaths("~/pshome/Rlibs/4.2/")

bams = Sys.glob('atac_seq/data/out/bwa/merged_library/*.bam')

 #create beds from atac 
 system('pwd')
 for(bam in bams){
   nam = gsub('atac_seq/data/out/bwa/merged_library/|.mLb.clN.sorted.bam','',bam)
   print(nam)
   #system(paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=20G]" -q "long" -J ',nam,' -n 8 $(bedtools bamtobed -i ',bam, ' > atac_seq/data/genome_coverage/bed/', nam,'.bed)'))
   command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=20G]" -q "long" -J ', nam, ' -n 8 "bedtools bamtobed -i ', bam, ' > atac_seq/data/genome_coverage/bed/', nam, '.bed"')
   system(command)
 }


# create bed files for annotated peaks
library(tidyverse)
library(data.table)
peakfiles = Sys.glob("atac_seq/data/out/bwa/merged_library/macs2/broad_peak/*annotatePeaks.txt")
for(peakfile in peakfiles){
  nam = gsub('atac_seq/data/out/bwa/merged_library/macs2/broad_peak/|.mLb.clN_peaks.annotatePeaks.txt','',peakfile)
  
  # Read the original text file
  original_data <- fread(peakfile, header = TRUE)
  
  # Move the first column to the last position
  modified_data <- original_data %>%
    select(-1, everything())  # -1 represents the column to be moved to the last position
  
  # filter TSS peaks
  tss_peaks = modified_data %>% filter(Annotation %like% "promoter-TSS")
  #filter gene body peaks
  gb_peaks = modified_data %>% filter(Annotation %like% "intron|exon")
  
  # Save the modified data to new bed files
  #TSS
  write.table(tss_peaks, paste0('atac_seq/data/genome_coverage/peak_beds/TSS/',nam,'_TSS_peaks.bed'), sep = '\t', quote = FALSE, row.names = FALSE)  
  # gene body
  write.table(gb_peaks, paste0('atac_seq/data/genome_coverage/peak_beds/genebody/',nam,'_genebody_peaks.bed'), sep = '\t', quote = FALSE, row.names = FALSE)
}


# retrieve the peak beds & calculate coverage
beds = Sys.glob('atac_seq/data/genome_coverage/bed/*.bed')
for(bed in beds){
  nam = gsub('atac_seq/data/genome_coverage/bed/|.bed','',bed)
  # TSS
  command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=50G]" -q "long" -J ', nam, '_tss -n 8 "bedtools coverage -header -a atac_seq/data/genome_coverage/peak_beds/TSS/', nam, '_TSS_peaks.bed -b ', bed, ' > atac_seq/data/genome_coverage/results/TSS/', nam, '_coverage_per_peak_TSS.bed"')
  system(command)
  # gene body
  command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=50G]" -q "long" -J ', nam, '_gb -n 8 "bedtools coverage -header -a atac_seq/data/genome_coverage/peak_beds/genebody/', nam, '_genebody_peaks.bed -b ', bed, ' > atac_seq/data/genome_coverage/results/genebody/', nam, '_coverage_per_peak_genebody.bed"')
  system(command)
  #union peaks
  command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=50G]" -q "long" -J ', nam, '_gb -n 8 "bedtools coverage -header -a atac_seq/data/genome_coverage/peak_beds/genebody/', nam, '_genebody_peaks.bed -b ', bed, ' > atac_seq/data/genome_coverage/results/genebody/', nam, '_coverage_per_peak_genebody.bed"')
  system(command)
  #command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=100G]" -q "long" -J ', nam, ' -n 8 bedtools coverage -a atac_seq/data/genome_coverage/referencegenome_bins.bed -b ',bed,' > ',nam,'_coverage_per_bin.bed')
  #system(command)
}








# calculate average coverage
library(tidyverse)
library(data.table)

# 1 TSS
resultsTSS = Sys.glob("atac_seq/data/genome_coverage/results/TSS/*.bed")
lib_sizes = fread("atac_seq/data/genome_coverage/fastqc_sequence_counts_plot-1.tsv") # total number of aligend reads from fastqc for normalisation
lib_sizes$Category = gsub("_T1.*", "", lib_sizes$Category)





coverage_df_lst = list()
for(res in resultsTSS){
  nam = gsub('atac_seq/data/genome_coverage/results/TSS/|_coverage_per_peak_TSS.bed','',res)
  # Read the coverage file into a data frame
  coverage_df <- fread(res, header = F)
  
  # supply last 5 colnames with correct names
  last_colnames <- c('peakID', 'overlap_reads', 'overlap_bases', 'length', 'covered_bases_percent')
  colnames(coverage_df)[(ncol(coverage_df)-4):ncol(coverage_df)] <- last_colnames
  
  coverage_df = select(coverage_df, c('overlap_reads', 'overlap_bases', 'length', 'covered_bases_percent'))
  
  # normalise reads by library depth
  lib_size = mean(lib_sizes[which(lib_sizes$Category == nam),"Unique Reads"]$`Unique Reads`) # there are always two values per library, use the mean
  coverage_df$normalised_rpm = (coverage_df$overlap_reads/lib_size)*1E6
  
  # normalise by peak length
  coverage_df$peak_read_density = coverage_df$normalised_rpm/coverage_df$length
  
  
  coverage_df_lst[[nam]] = coverage_df
  
}

coverage_df_long = rbindlist(coverage_df_lst, idcol = 'sample')

# add addtional columns 'culture' and 'replicate' for plotting
coverage_df_long$culture = gsub("_.*", "", coverage_df_long$sample) %>% as.factor() %>% dplyr::recode_factor(culture01 = "Culture +/+", culture02 = "Culture +/-", culture03 = "Culture -/-")
coverage_df_long$replicate = gsub(".*_", "", coverage_df_long$sample) 

library(ggpubr)

TSSgg = ggplot(coverage_df_long, aes(x = sample, y = peak_read_density, colour = culture)) + geom_boxplot() + ylim(c(0,0.05)) +
  theme_pubclean() + scale_colour_manual(values = c("#808080","#FC9898","#FC6666"),aesthetics = "colour") +
  ylab("Peak Read Density [rpm/bp]") + xlab(element_blank()) + theme(axis.text.x = element_blank()) +
  theme(legend.title = element_blank()) + ggtitle("TSS")

TSSgg
ggsave(plot = TSSgg,filename = "atac_seq/data/genome_coverage/plots/peak_read_density_TSS.pdf")


# also plot averages and compare means

mean_peak_read_density_df = coverage_df_long %>%
  group_by(sample) %>%
  summarize(Mean = mean(peak_read_density, na.rm=TRUE))

library(ggpubr)
mean_peak_read_density_df$culture = rep(c("Culture +/+","Culture +/-","Culture -/-"), each = 3) %>% factor(levels = c("Culture +/+","Culture +/-","Culture -/-"))


my_comparisons <- list( c("Culture +/+", "Culture +/-"), c("Culture +/+", "Culture -/-"), c("Culture +/-", "Culture -/-") )

TSSavggg = ggplot(mean_peak_read_density_df, aes(x = culture, y = Mean, colour = culture)) + geom_point() + ylim(c(0,0.05)) +
  theme_pubclean() + scale_colour_manual(values = c("#808080","#FC9898","#FC6666"),aesthetics = "colour") +
  ylab("Average Peak Read Density [rpm/bp]") + xlab(element_blank()) + theme(axis.text.x = element_blank()) +
  theme(legend.title = element_blank()) + theme(legend.position = "right") + ggtitle ("Mean Peak Read Density at TSS") +
  # Add pairwise comparisons p-value
stat_compare_means(comparisons = my_comparisons, method = "t.test", label = "p.signif", label.y = c(0.02, 0.025, 0.03))+
  stat_compare_means(label.y = 0.04, method = "anova")     # Add global Anova p-value

TSSavggg

ggsave(plot = TSSavggg,filename = "atac_seq/data/genome_coverage/plots/avg_peak_read_density_TSS.pdf")







# 2 genebody
resultsgenebody = Sys.glob("atac_seq/data/genome_coverage/results/genebody/*.bed")
lib_sizes = fread("atac_seq/data/genome_coverage/fastqc_sequence_counts_plot-1.tsv") # total number of aligend reads from fastqc for normalisation
lib_sizes$Category = gsub("_T1.*", "", lib_sizes$Category)



avg_coverage_df = data.frame(matrix(ncol = 2, nrow = 0))
colnames(avg_coverage_df) = c("sample", "avg_coverage")
coverage_df_lst_gb = list()
for(res in resultsgenebody){
  nam = gsub('atac_seq/data/genome_coverage/results/genebody/|_coverage_per_peak_genebody.bed','',res)
  # Read the coverage file into a data frame
  coverage_df <- fread(res, header = F)
  
  # supply last 5 colnames with correct names
  last_colnames <- c('peakID', 'overlap_reads', 'overlap_bases', 'length', 'covered_bases_percent')
  colnames(coverage_df)[(ncol(coverage_df)-4):ncol(coverage_df)] <- last_colnames
  
  coverage_df = select(coverage_df, c('overlap_reads', 'overlap_bases', 'length', 'covered_bases_percent'))
  
  # normalise reads by library depth
  lib_size = mean(lib_sizes[which(lib_sizes$Category == nam),"Unique Reads"]$`Unique Reads`) # there are always two values per library, use the mean
  coverage_df$normalised_rpm = (coverage_df$overlap_reads/lib_size)*1E6
  
  # normalise by peak length
  coverage_df$peak_read_density = coverage_df$normalised_rpm/coverage_df$length
  
  
  coverage_df_lst_gb[[nam]] = coverage_df
  
  # calculate average coverage
  avg_coverage = mean(coverage_df$overlap_reads)
  
  tmp = data.frame("sample" = nam, "avg_coverage" = avg_coverage)
  
  avg_coverage_df = rbind(avg_coverage_df, tmp)
  
}

coverage_df_gb_long = rbindlist(coverage_df_lst_gb, idcol = 'sample')

# add addtional columns 'culture' and 'replicate' for plotting
coverage_df_gb_long$culture = gsub("_.*", "", coverage_df_gb_long$sample) %>% as.factor() %>% dplyr::recode_factor(culture01 = "Culture +/+", culture02 = "Culture +/-", culture03 = "Culture -/-")
coverage_df_gb_long$replicate = gsub(".*_", "", coverage_df_gb_long$sample) 



library(ggpubr)

genebodygg = ggplot(coverage_df_gb_long, aes(x = sample, y = peak_read_density, colour = culture)) + geom_boxplot() + ylim(c(0,0.05)) +
  theme_pubclean() + scale_colour_manual(values = c("#808080","#FC9898","#FC6666"),aesthetics = "colour") +
  ylab("Peak Read Density [rpm/bp]") + xlab(element_blank()) + theme(axis.text.x = element_blank()) +
  theme(legend.title = element_blank()) + ggtitle("Gene Body")

genebodygg
ggsave(plot = genebodygg,filename = "atac_seq/data/genome_coverage/plots/peak_read_density_genebody.pdf")





# also plot averages and compare means
mean_peak_read_density_df_gb = coverage_df_gb_long %>%
  group_by(sample) %>%
  summarize(Mean = mean(peak_read_density, na.rm=TRUE))

library(ggpubr)
mean_peak_read_density_df_gb$culture = rep(c("Culture +/+","Culture +/-","Culture -/-"), each = 3) %>% factor(levels = c("Culture +/+","Culture +/-","Culture -/-"))


my_comparisons <- list( c("Culture +/+", "Culture +/-"), c("Culture +/+", "Culture -/-"), c("Culture +/-", "Culture -/-") )

GBavggg = ggplot(mean_peak_read_density_df_gb, aes(x = culture, y = Mean, colour = culture)) + geom_point() + ylim(c(0,0.05)) +
  theme_pubclean() + scale_colour_manual(values = c("#808080","#FC9898","#FC6666"),aesthetics = "colour") +
  ylab("Average Peak Read Density [rpm/bp]") + xlab(element_blank()) + theme(axis.text.x = element_blank()) +
  theme(legend.title = element_blank()) + theme(legend.position = "right") + ggtitle ("Mean Peak Read Density at Gene Body") +
  # Add pairwise comparisons p-value
  stat_compare_means(comparisons = my_comparisons, method = "t.test", label = "p.signif", label.y = c(0.02, 0.025, 0.03))+
  stat_compare_means(label.y = 0.04, method = "anova")     # Add global Anova p-value

GBavggg

ggsave(plot = GBavggg,filename = "atac_seq/data/genome_coverage/plots/avg_peak_read_density_genebody.pdf")







# part 2
#do the same, but for only consesus peaks

cons_peaks = "atac_seq/data/out/bwa/merged_library/macs2/broad_peak/consensus/consensus_peaks.mLb.clN.annotatePeaks.txt"
nam = "consensus_peaks"

# Read the original text file
original_data <- fread(cons_peaks, header = TRUE)

# Move the first column to the last position
modified_data <- original_data %>%
  select(-1, everything())  # -1 represents the column to be moved to the last position

# filter TSS peaks
tss_peaks = modified_data %>% filter(Annotation %like% "promoter-TSS")
#filter gene body peaks
gb_peaks = modified_data %>% filter(Annotation %like% "intron|exon")

# Save the modified data to new bed files
#TSS
write.table(tss_peaks, paste0('atac_seq/data/genome_coverage/peak_beds/TSS/consesuspeaks_TSS.bed'), sep = '\t', quote = FALSE, row.names = FALSE)  
# gene body
write.table(gb_peaks, paste0('atac_seq/data/genome_coverage/peak_beds/genebody/consesuspeaks_genebody.bed'), sep = '\t', quote = FALSE, row.names = FALSE)


# retrieve the peak beds & calculate coverage
beds = Sys.glob('atac_seq/data/genome_coverage/bed/*.bed')
 for(bed in beds){
   nam = gsub('atac_seq/data/genome_coverage/bed/|.bed','',bed)
   # TSS
   command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=50G]" -q "long" -J ', nam, '_tss -n 8 "bedtools coverage -header -a atac_seq/data/genome_coverage/peak_beds/TSS/consesuspeaks_TSS.bed -b ', bed, ' > atac_seq/data/genome_coverage/results/consensus_peaks/TSS/', nam, '_coverage_per_peak_TSS.bed"')
   system(command)
   # gene body
   command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=50G]" -q "long" -J ', nam, '_gb -n 8 "bedtools coverage -header -a atac_seq/data/genome_coverage/peak_beds/genebody/consesuspeaks_genebody.bed -b ', bed, ' > atac_seq/data/genome_coverage/results/consensus_peaks/genebody/', nam, '_coverage_per_peak_genebody.bed"')
   system(command)
 }


# 1 TSS
resultsTSS = Sys.glob("atac_seq/data/genome_coverage/results/consensus_peaks/TSS/*.bed")
lib_sizes = fread("atac_seq/data/genome_coverage/fastqc_sequence_counts_plot-1.tsv") # total number of aligend reads from fastqc for normalisation
lib_sizes$Category = gsub("_T1.*", "", lib_sizes$Category)



avg_coverage_df = data.frame(matrix(ncol = 2, nrow = 0))
colnames(avg_coverage_df) = c("sample", "avg_coverage")
coverage_df_lst = list()
for(res in resultsTSS){
  nam = gsub('atac_seq/data/genome_coverage/results/consensus_peaks/TSS/|_coverage_per_peak_TSS.bed','',res)
  # Read the coverage file into a data frame
  coverage_df <- fread(res, header = F)
  
  # supply last 5 colnames with correct names
  last_colnames <- c('peakID', 'overlap_reads', 'overlap_bases', 'length', 'covered_bases_percent')
  colnames(coverage_df)[(ncol(coverage_df)-4):ncol(coverage_df)] <- last_colnames
  
  coverage_df = select(coverage_df, c('overlap_reads', 'overlap_bases', 'length', 'covered_bases_percent'))
  
  # normalise reads by library depth
  lib_size = mean(lib_sizes[which(lib_sizes$Category == nam),"Unique Reads"]$`Unique Reads`) # there are always two values per library, use the mean
  coverage_df$normalised_rpm = (coverage_df$overlap_reads/lib_size)*1E6
  
  # normalise by peak length
  coverage_df$peak_read_density = coverage_df$normalised_rpm/coverage_df$length
  
  
  coverage_df_lst[[nam]] = coverage_df
  
  # calculate average coverage
  avg_coverage = mean(coverage_df$overlap_reads)
  
  tmp = data.frame("sample" = nam, "avg_coverage" = avg_coverage)
  
  avg_coverage_df = rbind(avg_coverage_df, tmp)
  
}

coverage_df_long = rbindlist(coverage_df_lst, idcol = 'sample')

# add addtional columns 'culture' and 'replicate' for plotting
coverage_df_long$culture = gsub("_.*", "", coverage_df_long$sample) %>% as.factor() %>% dplyr::recode_factor(culture01 = "Culture +/+", culture02 = "Culture +/-", culture03 = "Culture -/-")
coverage_df_long$replicate = gsub(".*_", "", coverage_df_long$sample) 

library(ggpubr)


# Perform ANOVA with replicate as a random effect
anova_result <- aov(peak_read_density ~ culture + Error(replicate/culture), data = coverage_df_long)
anova_summary = summary(anova_result)

anova_table <- anova_summary[[2]]
p_value <- anova_table[[1]]$'Pr(>F)'[1]

TSSgg = ggplot(coverage_df_long, aes(x = sample, y = peak_read_density, colour = culture)) + geom_boxplot() + ylim(c(0,0.02)) +
  theme_pubclean() + scale_colour_manual(values = c("#808080","#FC9898","#FC6666"),aesthetics = "colour") +
  ylab("Peak Read Density [rpm/bp]") + xlab(element_blank()) + theme(axis.text.x = element_blank()) +
  theme(legend.title = element_blank()) + ggtitle("Consensus Peaks at TSS") +
  annotate("rect", xmin = .5, xmax = 4.5,
           ymin = 0.016,  ymax = 0.018, fill = "lightgray")+
  annotate("text", x = 2.5, y = 0.017, 
           label = paste("ANOVA p-value:", format(p_value, digits = 3)), 
           size = 2.9, color = "black", )

TSSgg
ggsave(plot = TSSgg,filename = "atac_seq/data/genome_coverage/plots/consensuspeak_read_density_TSS.pdf", width = 4, height = 4, dpi = 600)


# also plot averages and compare means

mean_peak_read_density_df = coverage_df_long %>%
  group_by(sample) %>%
  summarize(Mean = mean(peak_read_density, na.rm=TRUE))

library(ggpubr)
mean_peak_read_density_df$culture = rep(c("Culture +/+","Culture +/-","Culture -/-"), each = 3) %>% factor(levels = c("Culture +/+","Culture +/-","Culture -/-"))


my_comparisons <- list( c("Culture +/+", "Culture +/-"), c("Culture +/+", "Culture -/-"), c("Culture +/-", "Culture -/-") )

TSSavggg = ggplot(mean_peak_read_density_df, aes(x = culture, y = Mean, colour = culture)) + geom_point() + ylim(c(0,0.011)) +
  theme_pubclean() + scale_colour_manual(values = c("#808080","#FC9898","#FC6666"),aesthetics = "colour") +
  ylab("Average Peak Read Density [rpm/bp]") + xlab(element_blank()) + theme(axis.text.x = element_blank()) +
  theme(legend.title = element_blank()) + theme(legend.position = "right") + 
  ggtitle ("Mean Peak Read Density of Consensus Peaks at TSS") + 
  theme(plot.title = element_text(size = 10)) +
  # Add pairwise comparisons p-value
  stat_compare_means(comparisons = my_comparisons, method = "t.test", label = "p.signif", label.y = c(0.008, 0.009, 0.0085), show.legend = FALSE)+
  stat_compare_means(label.y = 0.01, method = "anova", show.legend = FALSE)     # Add global Anova p-value

TSSavggg

ggsave(plot = TSSavggg,filename = "atac_seq/data/genome_coverage/plots/consensuspeak_avg_peak_read_density_TSS.pdf", width = 4, height = 4)











# 2 genebody
resultsgenebody = Sys.glob("atac_seq/data/genome_coverage/results/consensus_peaks/genebody/*.bed")
lib_sizes = fread("atac_seq/data/genome_coverage/fastqc_sequence_counts_plot-1.tsv") # total number of aligend reads from fastqc for normalisation
lib_sizes$Category = gsub("_T1.*", "", lib_sizes$Category)



avg_coverage_df = data.frame(matrix(ncol = 2, nrow = 0))
colnames(avg_coverage_df) = c("sample", "avg_coverage")
coverage_df_lst_gb = list()
for(res in resultsgenebody){
  nam = gsub('atac_seq/data/genome_coverage/results/consensus_peaks/genebody/|_coverage_per_peak_genebody.bed','',res)
  # Read the coverage file into a data frame
  coverage_df <- fread(res, header = F)
  
  # supply last 5 colnames with correct names
  last_colnames <- c('peakID', 'overlap_reads', 'overlap_bases', 'length', 'covered_bases_percent')
  colnames(coverage_df)[(ncol(coverage_df)-4):ncol(coverage_df)] <- last_colnames
  
  coverage_df = dplyr::select(coverage_df, c('overlap_reads', 'overlap_bases', 'length', 'covered_bases_percent'))
  
  # normalise reads by library depth
  lib_size = mean(lib_sizes[which(lib_sizes$Category == nam),"Unique Reads"]$`Unique Reads`) # there are always two values per library, use the mean
  coverage_df$normalised_rpm = (coverage_df$overlap_reads/lib_size)*1E6
  
  # normalise by peak length
  coverage_df$peak_read_density = coverage_df$normalised_rpm/coverage_df$length
  
  
  coverage_df_lst_gb[[nam]] = coverage_df
  
  # calculate average coverage
  avg_coverage = mean(coverage_df$overlap_reads)
  
  tmp = data.frame("sample" = nam, "avg_coverage" = avg_coverage)
  
  avg_coverage_df = rbind(avg_coverage_df, tmp)
  
}

coverage_df_gb_long = rbindlist(coverage_df_lst_gb, idcol = 'sample')

# add addtional columns 'culture' and 'replicate' for plotting
coverage_df_gb_long$culture = gsub("_.*", "", coverage_df_gb_long$sample) %>% as.factor() %>% dplyr::recode_factor(culture01 = "Culture +/+", culture02 = "Culture +/-", culture03 = "Culture -/-")
coverage_df_gb_long$replicate = gsub(".*_", "", coverage_df_gb_long$sample) 


# Perform ANOVA with replicate as a random effect
anova_result <- aov(peak_read_density ~ culture + Error(replicate/culture), data = coverage_df_gb_long)
anova_summary = summary(anova_result)

anova_table <- anova_summary[[2]]
p_value <- anova_table[[1]]$'Pr(>F)'[1]
 

library(ggpubr)

genebodygg = ggplot(coverage_df_gb_long, aes(x = sample, y = peak_read_density, colour = culture)) + geom_boxplot() + ylim(c(0,0.02)) +
  theme_pubclean() + scale_colour_manual(values = c("#808080","#FC9898","#FC6666"),aesthetics = "colour") +
  ylab("Peak Read Density [rpm/bp]") + xlab(element_blank()) + theme(axis.text.x = element_blank()) +
  ggtitle ("Peak Read Density of Consensus Peaks at Gene Body") + 
  theme(plot.title = element_text(size = 10)) +
  annotate("rect", xmin = .5, xmax = 4.5,
           ymin = 0.016,  ymax = 0.018, fill = "lightgray")+
  annotate("text", x = 2.5, y = 0.017, 
           label = paste("ANOVA p-value:", format(p_value, digits = 3)), 
           size = 3, color = "black", ) +
  theme(legend.title = element_blank())

genebodygg
ggsave(plot = genebodygg,filename = "atac_seq/data/genome_coverage/plots/consensus_peak_read_density_genebody.pdf", width = 4, height = 4)



# also plot averages and compare means
mean_peak_read_density_df_gb = coverage_df_gb_long %>%
  group_by(sample) %>%
  summarize(Mean = mean(peak_read_density, na.rm=TRUE))

library(ggpubr)
mean_peak_read_density_df_gb$culture = rep(c("Culture +/+","Culture +/-","Culture -/-"), each = 3) %>% factor(levels = c("Culture +/+","Culture +/-","Culture -/-"))


my_comparisons <- list( c("Culture +/+", "Culture +/-"), c("Culture +/+", "Culture -/-"), c("Culture +/-", "Culture -/-") )

GBavggg = ggplot(mean_peak_read_density_df_gb, aes(x = culture, y = Mean, colour = culture)) + geom_point() + ylim(c(0,0.011)) +
  theme_pubclean() + scale_colour_manual(values = c("#808080","#FC9898","#FC6666"),aesthetics = "colour") +
  ylab("Average Peak Read Density [rpm/bp]") + xlab(element_blank()) + theme(axis.text.x = element_blank()) +
  theme(legend.title = element_blank()) + theme(legend.position = "right") + ggtitle ("Mean Peak Read Density of Consensus Peaks at Gene Body") +
  theme(plot.title = element_text(size = 10)) +
  # Add pairwise comparisons p-value
  stat_compare_means(comparisons = my_comparisons, method = "t.test", label = "p.signif", label.y = c(0.008, 0.009, 0.0085), show.legend = F)+
  stat_compare_means(label.y = 0.01, method = "anova", show.legend = F)     # Add global Anova p-value

GBavggg

ggsave(plot = GBavggg,filename = "atac_seq/data/genome_coverage/plots/consensus_avg_peak_read_density_genebody.pdf", width = 4, height = 4)


