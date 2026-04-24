
.libPaths("~/pshome/Rlibs/4.2/")
library(rmspc)
library(tidyverse)
library(data.table)
macs2dir = "/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/bwa/merged_library/macs2/broad_peak"


fcountsdf = fread(paste0(macs2dir, "/consensus/consensus_peaks.mLb.clN.featureCounts.txt"))
summary(fcountsdf)

bool_peaks = fread(paste0(macs2dir, "/consensus/consensus_peaks.mLb.clN.boolean.txt"))

# Convert columns 7 to 15 to boolean (logical) data type
bool_peaks[, (7:15) := lapply(.SD, as.logical), .SDcols = 7:15]

# Apply the function with trimming white spaces
anno_peaks = apply(bool_peaks, 1, FUN = function(x) {
  x <- trimws(x) # Trim white spaces
  x <- as.logical(x) # Convert to logical
  
  # Initialize result as "nd"
  result <- "nd"
  
  # Check conditions and assign labels
  if (sum(x[7:9]) >= 2 & sum(x[10:12]) <= 1 & sum(x[13:15]) <= 1) {
    result <- "EPI_peaks"
  } else if (sum(x[7:9]) <= 1 & sum(x[10:12]) >= 2 & sum(x[13:15]) >= 2) {
    result <- "NE_peaks"
  } else if (sum(x[7:9]) >= 2 & sum(x[10:12]) >= 2 & sum(x[13:15]) >= 2) {
    result <- "common_peaks"
  }
  return(result)
})

# Print the result
table(anno_peaks)


bed = fread(Sys.glob(paste0(macs2dir, "/consensus/consensus_peaks*.bed")))


bed_epi = bed[which(anno_peaks == "EPI_peaks"),] %>% 
  .[which(.$V1 %like% "chr\\d$|chr\\d.$|chrX"),] # filter odd extra chromosomes 
fwrite(bed_epi, file = "atac_seq/data/genome_coverage/peak_beds/NE_EPI_common/EPI_peaks.bed", col.names = F, sep = "\t")
bed_NE = bed[which(anno_peaks == "NE_peaks"),] %>% 
  .[which(.$V1 %like% "chr\\d$|chr\\d.$|chrX"),] # filter odd extra chromosomes 
fwrite(bed_NE, file = "atac_seq/data/genome_coverage/peak_beds/NE_EPI_common/NE_peaks.bed", col.names = F, sep = "\t")
bed_common = bed[which(anno_peaks == "common_peaks"),] %>% 
  .[which(.$V1 %like% "chr\\d$|chr\\d.$|chrX"),] # filter odd extra chromosomes 
fwrite(bed_common, file = "atac_seq/data/genome_coverage/peak_beds/NE_EPI_common/common_peaks.bed", col.names = F, sep = "\t")



 # check bigwig files

table(bed_epi$V1)


























