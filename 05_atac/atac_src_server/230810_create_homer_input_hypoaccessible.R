library(tidyverse)

load("/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/bwa/merged_replicate/macs2/broad_peak/consensus/deseq2/consensus_peaks.mRp.clN.dds.RData")

colData(dds)$Group2 = factor(colData(dds)$Group2, levels = paste0("REP", 1:3))
colData(dds)$cellstate = factor(rep(c("NE", "EPI", "NE"), each = 3)) 

design(dds) = ~cellstate

dds = DESeq(dds)

resultsNames(dds)

res = results(dds, name = "cellstate_NE_vs_EPI")

# keep only those up in NE
downinNE = dplyr::filter(data.frame(res), padj <= 0.05 & log2FoldChange <= -1) ##### here lies the difference !!

# see if log2FC and padj make sense
summary(downinNE)

# load annotations
peak_annotations = data.table::fread("/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/bwa/merged_replicate/macs2/broad_peak/consensus/consensus_peaks.mRp.clN.annotatePeaks.txt")

# set Peak ID column
downinNE$peakID = rownames(downinNE)
names(peak_annotations)[1] = "peakID"


homer_in = left_join(downinNE, peak_annotations[,1:5], by = "peakID")

homer_in = homer_in[,7:11]

oldnames = names(homer_in)
names(homer_in) = c("Unique Peak ID", "chromosome", "starting position", "ending position", "Strand")

head(homer_in)
write.table(homer_in, file = "atac_seq/src/230810_1058_homer_input_NE_hypo.txt", quote = F, row.names = F, col.names = F, sep = "\t")


# run homer
#dir.create("atac_seq/data/out/homer")
system('module load homer/4.11 && bsub -R "rusage[mem=100G]" -q "long" -J "homer"  -n 20 findMotifsGenome.pl /omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/src/230810_1058_homer_input_NE_hypo.txt  hg38 /omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/homer_hypoaccessible/ -size 200 -preparsedDir /omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/homer/genome')
