.libPaths("~/pshome/Rlibs/4.2/")


# retrieve the peak beds & calculate coverage
beds = Sys.glob('atac_seq/data/genome_coverage/bed/*.bed') # these are the beds with the coverage for each ATAC sample
for(bed in beds){
  nam = gsub('atac_seq/data/genome_coverage/bed/|.bed','',bed)
  # create command and for each set of peaks
  # shared peaks
  command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=50G]" -q "medium" -J ', nam, '_common -n 8 "bedtools coverage -header -a atac_seq/data/genome_coverage/peak_beds/NE_EPI_common/common_peaks.bed -b ', bed, ' > atac_seq/data/genome_coverage/peak_beds/NE_EPI_common/coverage/common/', nam, '_coverage_per_peak_common.bed"')
  system(command)
  # EPI
  command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=50G]" -q "medium" -J ', nam, '_epi -n 8 "bedtools coverage -header -a atac_seq/data/genome_coverage/peak_beds/NE_EPI_common/EPI_peaks.bed -b ', bed, ' > atac_seq/data/genome_coverage/peak_beds/NE_EPI_common/coverage/EPI/', nam, '_coverage_per_peak_EPI.bed"')
  system(command)
  # NE
  command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=50G]" -q "medium" -J ', nam, '_ne -n 8 "bedtools coverage -header -a atac_seq/data/genome_coverage/peak_beds/NE_EPI_common/NE_peaks.bed -b ', bed, ' > atac_seq/data/genome_coverage/peak_beds/NE_EPI_common/coverage/NE/', nam, '_coverage_per_peak_NE.bed"')
  system(command)
}

resdir = "/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/genome_coverage/peak_beds/NE_EPI_common/coverage"
for(peakset in c("common", "EPI", "NE")){
  results = Sys.glob(paste0(resdir, "/", peakset, "/*.bed"))
  lib_sizes = fread("atac_seq/data/genome_coverage/fastqc_sequence_counts_plot-1.tsv") # total number of aligend reads from fastqc for normalisation
  lib_sizes$Category = gsub("_T1.*", "", lib_sizes$Category)
  
  
  
  avg_coverage_df = data.frame(matrix(ncol = 2, nrow = 0))
  colnames(avg_coverage_df) = c("sample", "avg_coverage")
  coverage_df_lst = list()
  for(res in results){
    nam = gsub('.*/|_coverage_per_peak_.*.bed','',res)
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
  
}
