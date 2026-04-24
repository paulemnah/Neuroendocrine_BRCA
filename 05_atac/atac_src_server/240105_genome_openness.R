.libPaths("~/pshome/Rlibs/4.2/")
bams = Sys.glob('atac_seq/data/out/bwa/merged_library/*.bam')

# create beds from atac 
system('pwd')
for(bam in bams){
  nam = gsub('atac_seq/data/out/bwa/merged_library/|.mLb.clN.sorted.bam','',bam)
  print(nam)
  #system(paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=20G]" -q "long" -J ',nam,' -n 8 $(bedtools bamtobed -i ',bam, ' > atac_seq/data/genome_coverage/bed/', nam,'.bed)'))
  command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=20G]" -q "long" -J ', nam, ' -n 8 "bedtools bamtobed -i ', bam, ' > atac_seq/data/genome_coverage/bed/', nam, '.bed"')
  system(command)
}



# create the bins
genome_file = atac_seq/data/genome_coverage/hg38.chrom.sizes
command = 'module load bedtools/2.29.2 && bsub -R "rusage[mem=20G]" -q "long" -n 8 bedtools makewindows -g atac_seq/data/genome_coverage/hg38.chrom.sizes -w 1000 > atac_seq/data/genome_coverage/referencegenome_bins.bed'
system('module load bedtools/2.29.2 && bsub -R "rusage[mem=20G]" -q "long" -n 8 bedtools makewindows -g atac_seq/data/genome_coverage/hg38.chrom.sizes -w 1000 > atac_seq/data/genome_coverage/referencegenome_bins.bed')

#calculate coverage
beds = Sys.glob('atac_seq/data/genome_coverage/bed/*.bed')
for(bed in beds){
  nam = gsub('atac_seq/data/genome_coverage/bed/|.bed','',bed)
  command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=200G]" -q "long" -J ', nam, ' -n 8 "bedtools coverage -a atac_seq/data/genome_coverage/referencegenome_bins.bed -b ', bed, ' > atac_seq/data/genome_coverage/results/', nam, '_coverage_per_bin.bed"')
  system(command)
  #command <- paste0('module load bedtools/2.29.2 && bsub -R "rusage[mem=100G]" -q "long" -J ', nam, ' -n 8 bedtools coverage -a atac_seq/data/genome_coverage/referencegenome_bins.bed -b ',bed,' > ',nam,'_coverage_per_bin.bed')
  #system(command)
}


# calculate avergae coverage
library(tidyverse)
results = Sys.glob("atac_seq/data/genome_coverage/results/*bin.bed")


avg_coverage_df = data.frame(matrix(ncol = 2, nrow = 0))
colnames(avg_coverage_df) = c("sample", "avg_coverage")
for(res in results){
  nam = gsub('atac_seq/data/genome_coverage/results/|_coverage_per_bin.bed','',res)
  # Read the coverage file into a data frame
  coverage_df <- read.table(res, header = FALSE, col.names = c('chrom', 'start', 'end', 'overlap_reads', 'overlap_bases', 'length', 'covered_bases_percent'))
  
 # calculate average coverage
  avg_coverage = mean(coverage_df$overlap_reads)
  
  tmp = data.frame("sample" = nam, "avg_coverage" = avg_coverage)
  
  avg_coverage_df = rbind(avg_coverage_df, tmp)
}


