# ---- Packages ----
setwd('~/pshome/IBC1058/')
.libPaths('~/pshome/Rlibs/4.4/')
pkgs <- c(
  "tidyverse","data.table","DESeq2","fgsea","GSVA","msigdbr","ggpubr",
  "BiocParallel","maftools","VariantAnnotation","GenomicRanges","biomaRt",
  "Rsubread","Rsamtools","org.Hs.eg.db","AnnotationDbi"
)
#for(p in pkgs){ if(!requireNamespace(p, quietly=TRUE)) BiocManager::install(p, ask=FALSE) }
lapply(pkgs, library, character.only=TRUE)
register(MulticoreParam(12))

# ---- Paths (edit these) ----
rna_counts_file   <- "data/05_rna_proteome/revisions/rnaseq_gene_counts.tsv"
rna_meta_file     <- "data/05_rna_proteome/revisions/rnaseq_sample_metadata.tsv" # sample, group columns (see below)

# Genomics
vcf_files <- list(
  "germline" = "wgs/germline.vcf.gz",
  "Ep_tumour"= "wgs/tumour_Ep.vcf.gz",
  "NE_tumour"= "wgs/tumour_NE.vcf.gz",
  "NE_cult1" = "wgs/NE_cult1.vcf.gz",
  "NE_cult2" = "wgs/NE_cult2.vcf.gz",
  "Epit_cult"= "wgs/Epit_cult.vcf.gz"
)

# CNV segments (BED-like: chr, start, end, seg.mean or copy_number, sample)
cnv_seg_file <- "wgs/cnv_segments.tsv"

# ATAC (optional – not requested explicitly for plots here, so omitted)

# miRNA resources (choose one route below)
# If you have BAMs aligned to hg38 for mRNA-seq:
bam_files <- c("bam/sample1.bam","bam/sample2.bam")     # parallel to rna_meta_file row order
mirbase_gff <- "mirbase/hsa.gff3"                       # miRNA features (mature/precursor); use hg38 coords
# If you’d rather use FASTQ + salmon against miRBase mature.fa (skip if BAM route):
fastq_table <- "mirna/fastq_table.tsv" # columns: sample, fastq1, [fastq2]
salmon_miR_index <- "mirbase/salmon_index_mature"

# Output folder
out_dir <- "analysis_out"
dir.create(out_dir, showWarnings = FALSE)



# rna_meta_file must have:
# sample_id, group
# groups for cultures: e.g. NE1, NE2 (or merged "NE"), Epit; 3 replicates each for cultures
# We'll also create a "super-group" for in vitro: NE (both NE cultures pooled) vs Epit

meta <- read_tsv(rna_meta_file)
stopifnot(all(file.exists(rna_counts_file)))
counts <- as.matrix(fread(rna_counts_file) %>% column_to_rownames("gene"))

# Optional: map gene symbols -> ENSEMBL (if counts are symbol-based)
if(any(grepl("^ENSG", rownames(counts))==FALSE)){
  conv <- AnnotationDbi::select(org.Hs.eg.db, keys=rownames(counts), 
                                columns=c("SYMBOL","ENSEMBL"), keytype="SYMBOL") %>%
    distinct(SYMBOL, .keep_all=TRUE) %>% drop_na(ENSEMBL)
  counts <- counts[rownames(counts) %in% conv$SYMBOL, , drop=FALSE]
  rownames(counts) <- conv$ENSEMBL[match(rownames(counts), conv$SYMBOL)]
}

