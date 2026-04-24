library(data.table)
library(tidyverse)

# 1) Read counts; set gene_id as rownames; drop 'name'
rna_counts_file   <- "data/05_rna_proteome/raw_counts_table_1058.csv"    # genes x samples (raw counts)

raw <- fread(rna_counts_file)            # header: gene_id,name,culture1,culture1,…
stopifnot(all(c("gene_id","name") %in% names(raw)))
counts <- as.data.frame(raw[, -c(1,2)])          # drop gene_id + name
rownames(counts) <- raw$gene_id

# 2) Ensure unique, valid sample column names
old_cols <- colnames(counts)
new_cols <- make.unique(old_cols, sep = "_rep")
colnames(counts) <- new_cols

# (Optional) If you want cleaner names per trio:
# This turns culture1, culture1.1, culture1.2 -> culture1_rep1, culture1_rep2, culture1_rep3
colnames(counts) <- ave(colnames(counts), sub("(.*?)(_rep\\d+)?$", "\\1", colnames(counts)),
                        FUN = function(x) paste0(sub("(_rep\\d+)?$", "", x), "_rep", seq_along(x)))

# 3) Build a minimal metadata template
meta <- tibble(
  sample_id = colnames(counts),
  group = case_when(
    grepl("^culture1", sample_id) ~ "NE",     # adjust: NE vs Epit for each culture bucket
    grepl("^culture2", sample_id) ~ "NE",
    grepl("^culture3", sample_id) ~ "Epit",
    grepl("^tumor11", sample_id)  ~ "Tumour_NE",  # single-rep tumour fractions: label explicitly
    grepl("^tumor21", sample_id)  ~ "Tumour_Ep",
    TRUE ~ "UNK"
  )
)


# Save both for the pipeline
fwrite(as.data.frame(counts) %>% rownames_to_column("gene"), "data/05_rna_proteome/revisions/rnaseq_gene_counts.tsv", sep = "\t")
write_tsv(meta, "data/05_rna_proteome/revisions/rnaseq_sample_metadata.tsv")
