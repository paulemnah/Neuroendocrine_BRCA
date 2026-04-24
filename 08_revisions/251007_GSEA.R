# ================================
# GSEA + GSVA for reviewer sets
# ================================
.libPaths('~/pshome/Rlibs/4.4')
suppressPackageStartupMessages({
  library(data.table); library(tidyverse); library(DESeq2)
  library(msigdbr); library(fgsea); library(GSVA); library(ggpubr)
  library(org.Hs.eg.db); library(AnnotationDbi)
})

# ---------- Inputs (EDIT) ----------
setwd('~/pshome/IBC1058/')
counts_file <- "data/05_rna_proteome/raw_counts_table_1058.csv" # gene x samples, raw counts if possible
meta_file   <- "data/05_rna_proteome/revisions/rnaseq_sample_metadata.tsv" # sample_id, group columns
out_dir     <- "data/revisions/GSEA"
contrast_iv <- c(NE = "NE", Epit = "Epit")  # in vitro super-groups

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------- Helpers ----------
norm_sample <- function(s){
  s %>%
    sub("^N9SB5N_", "", .) %>%
    sub("[-_]01.*$", "", .) %>%
    sub("_merged.*$", "", .) %>%
    sub("[._-]+$", "", .)
}

ens2sym <- function(ens_ids){
  m <- AnnotationDbi::select(org.Hs.eg.db, keys = ens_ids,
                             keytype = "ENSEMBL", columns = "SYMBOL") %>%
    distinct(ENSEMBL, .keep_all = TRUE)
  setNames(m$SYMBOL, m$ENSEMBL)
}

sym2ens <- function(symbols){
  m <- AnnotationDbi::select(org.Hs.eg.db, keys = symbols,
                             keytype = "SYMBOL", columns = "ENSEMBL") %>%
    distinct(SYMBOL, .keep_all = TRUE) %>% drop_na(ENSEMBL)
  setNames(m$ENSEMBL, m$SYMBOL)
}

# ---------- Load expression + metadata ----------
# expr0 after fread looks like:
#   gene_id   name    culture1_rep1  culture1_rep2 ...
# where gene_id = ENSG IDs, name = HGNC symbols

expr0 <- fread(counts_file)

# Give clear column names
setnames(expr0, c("gene_id","name"), c("ENSEMBL","SYMBOL"))

# Make replicate names unique
sample_cols <- names(expr0)[-(1:2)]
unique_names <- paste0(sample_cols, "_rep", ave(seq_along(sample_cols), sample_cols, FUN=seq_along))
setnames(expr0, c("ENSEMBL","SYMBOL", unique_names))

# Use Ensembl IDs as row identifiers for DESeq2
# (symbols are nice for plotting, but ENSG is unique)
expr0 <- expr0 %>% distinct(ENSEMBL, .keep_all=TRUE)

mat_counts <- as.matrix(expr0[,-c(1,2)])
rownames(mat_counts) <- expr0$ENSEMBL


# [1] "ENSEMBL" "SYMBOL" "culture1" "culture1_rep2" "culture1_rep3" ...

# if there is a 'name' column that’s a duplicate symbol, keep both
if("name" %in% names(expr0) && !"SYMBOL" %in% names(expr0)) setnames(expr0, "name", "SYMBOL")

meta <- fread(meta_file) %>% mutate(sample_id = norm_sample(sample_id))
# Harmonise sample names in the expression matrix
setnames(expr0, setdiff(names(expr0), "gene"),
         c("gene", norm_sample(setdiff(names(expr0), "gene")))[-1])

# Keep only samples present in metadata
keep <- intersect(names(expr0)[-1], meta$sample_id)
expr0 <- expr0[, c('ENSEMBL', "SYMBOL", keep), with = FALSE]
meta  <- meta %>% filter(sample_id %in% keep)


# ---------- Build in-vitro NE vs Epit dataset ----------
# Expect meta$group to label culture subtypes; create group2 = NE vs Epit
if(!"group" %in% names(meta)) stop("metadata must contain a 'group' column")
meta_iv <- meta %>%
  mutate(group2 = ifelse(grepl("NE", group, ignore.case = TRUE), "NE",
                         ifelse(grepl("Epit|Ep", group, ignore.case = TRUE), "Epit", group)))
# Subset to just NE/Epit cultures
iv_samples <- meta_iv %>% filter(group2 %in% c("NE","Epit")) %>% pull(sample_id)
dds_iv <- DESeqDataSetFromMatrix(countData = mat_counts[, iv_samples, drop=FALSE],
                                 colData = DataFrame(meta_iv %>% filter(sample_id %in% iv_samples)),
                                 design = ~ group2)
dds_iv <- dds_iv[rowSums(counts(dds_iv)) >= 10, ]
dds_iv <- DESeq(dds_iv, quiet=TRUE)
res_iv <- results(dds_iv, contrast = c("group2", contrast_iv["NE"], contrast_iv["Epit"]))
res_iv <- as.data.frame(res_iv) %>% rownames_to_column("ENSEMBL")

# Map ENSG → SYMBOL for ranking
ens2sym_map <- setNames(expr0$SYMBOL, expr0$ENSEMBL)
ens2sym_map
res_iv$SYMBOL <- unname(ens2sym_map[res_iv$ENSEMBL])
res_iv <- res_iv %>% filter(!is.na(SYMBOL)) %>% distinct(SYMBOL, .keep_all=TRUE)

# Ranking: Wald statistic is fine
ranks <- res_iv %>% filter(!is.na(stat)) %>%
  transmute(gene = SYMBOL, score = stat) %>%
  drop_na() %>%
  distinct(gene, .keep_all = TRUE)
rnk_vec <- setNames(ranks$score, ranks$gene)

# ---------- Collect gene sets (robust matching) ----------
# Reviewer list (as given, with minor spelling fix for FGFR2)
requested_sets <- c(
  # FGFR Reactome
  "REACTOME_DOWNSTREAM_SIGNALING_OF_ACTIVATED_FGFR",
  "REACTOME_SIGNALING_BY_FGFR",
  "REACTOME_SIGNALING_BY_FGFR1",
  "REACTOME_SIGNALING_BY_FGFR2",
  "REACTOME_SIGNALING_BY_FGFR3",
  "REACTOME_SIGNALING_BY_FGFR4",
  "REACTOME_DOWNSTREAM_SIGNALING_OF_ACTIVATED_FGFR1",
  "REACTOME_DOWNSTREAM_SIGNALING_OF_ACTIVATED_FGFR2",
  "REACTOME_DOWNSTREAM_SIGNALING_OF_ACTIVATED_FGFR3",
  "REACTOME_DOWNSTREAM_SIGNALING_OF_ACTIVATED_FGFR4",
  "REACTOME_FGFR1_LIGAND_BINDING_AND_ACTIVATION",
  "REACTOME_FGFR1B_LIGAND_BINDING_AND_ACTIVATION",
  "REACTOME_FGFR1C_LIGAND_BINDING_AND_ACTIVATION",
  "REACTOME_FGFR2_ALTERNATIVE_SPLICING",
  "REACTOME_FGFR2_LIGAND_BINDING_AND_ACTIVATION",
  "REACTOME_FGFR2B_LIGAND_BINDING_AND_ACTIVATION",
  "REACTOME_FGFR2C_LIGAND_BINDING_AND_ACTIVATION",
  "REACTOME_FGFR3_LIGAND_BINDING_AND_ACTIVATION",
  "REACTOME_FGFR3B_LIGAND_BINDING_AND_ACTIVATION",
  "REACTOME_SIGNALING_BY_FGFR_IN_DISEASE",
  "REACTOME_SIGNALING_BY_FGFR1_IN_DISEASE",
  # KEGG "MEDICUS" analogues (not in msigdbr; we’ll approximate)
  "KEGG_MEDICUS_REFERENCE_FGF_FGFR_PI3K_SIGNALING_PATHWAY",
  "KEGG_MEDICUS_REFERENCE_FGF_FGFR_RAS_ERK_SIGNALING_PATHWAY",
  # NE/Ep/HER2 & EMT
  "GOBP_NEUROENDOCRINE_CELL_DIFFERENTIATION",
  "GAVISH_3CA_METAPROGRAM_EPITHELIAL_NEUROENDOCRINE",
  "REACTOME_SIGNALING_BY_ERBB2",
  "REACTOME_DOWNREGULATION_OF_ERBB2_SIGNALING",
  "GOBP_ERBB2_SIGNALING_PATHWAY",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  # NCAM
  "REACTOME_NCAM1_INTERACTIONS",
  "GCM_NCAM1",
  "REACTOME_NCAM_SIGNALING_FOR_NEURITE_OUT_GROWTH",
  # CDK
  "REACTOME_DRUG_MEDIATED_INHIBITION_OF_CDK4_CDK6_ACTIVITY"
)

msig_reactome <- msigdbr(
  species = "Homo sapiens",
  collection = "C2",
  subcollection = "CP:REACTOME"
)
msig_kegg <- msigdbr(
  species = "Homo sapiens",
  collection = "C2",
  subcollection = "KEGG_MEDICUS"
)

msig_go_bp    <- msigdbr(species="Homo sapiens", category="C5", subcategory="GO:BP")
msig_hallmark <- msigdbr(species="Homo sapiens", category="H")
# GAVISH signature is in collections of “C8” (if present in your msigdbr version)
msig_c8 <- tryCatch(msigdbr(species="Homo sapiens", category="C8"), error=function(e) tibble())

pick_sets <- function(df, names_vec){
  out <- list()
  matched <- character(0)
  for(nm in names_vec){
    hit <- df %>% filter(gs_name == nm)
    if(nrow(hit)==0){
      # try loose match (exact end)
      hit <- df %>% filter(grepl(paste0("^", nm, "$"), gs_name, ignore.case = TRUE))
    }
    if(nrow(hit)==0){
      # try contains (fallback)
      hit <- df %>% filter(grepl(nm, gs_name, ignore.case = TRUE))
    }
    if(nrow(hit)>0){
      out[[nm]] <- unique(hit$gene_symbol)
      matched <- c(matched, nm)
    }
  }
  list(sets = out, matched = unique(matched))
}

# Reactome requested
react_hits <- pick_sets(msig_reactome, requested_sets)
# KEGG approximations for the two "MEDICUS" items
kegg_fgfr_like <- msig_kegg %>%
  filter(grepl("FGF|FGFR|PI3K|AKT|MAPK|ERK|RAS", gs_name, ignore.case = TRUE)) %>%
  split(.$gs_name) %>% lapply(\(d) unique(d$gene_symbol))

# GO/Hallmark
go_hits   <- pick_sets(msig_go_bp, requested_sets)
hall_hits <- pick_sets(msig_hallmark, requested_sets)

# GAVISH
gavish_set <- list()
if(nrow(msig_c8)){
  tmp <- msig_c8 %>% filter(gs_name == "GAVISH_3CA_METAPROGRAM_EPITHELIAL_NEUROENDOCRINE")
  if(nrow(tmp)) gavish_set[["GAVISH_3CA_METAPROGRAM_EPITHELIAL_NEUROENDOCRINE"]] <- unique(tmp$gene_symbol)
}

# NCAM extras may be in REACTOME/CGP; try broad search
ncam_extra <- msigdbr(species="Homo sapiens", category="C2") %>%
  filter(gs_name %in% c("REACTOME_NCAM1_INTERACTIONS","REACTOME_NCAM_SIGNALING_FOR_NEURITE_OUT_GROWTH","GCM_NCAM1")) %>%
  split(.$gs_name) %>% lapply(\(d) unique(d$gene_symbol))

# Combine all
all_sets <- c(react_hits$sets, kegg_fgfr_like, go_hits$sets, hall_hits$sets, gavish_set, ncam_extra)
# Drop trivially small/empty
all_sets <- all_sets[lengths(all_sets) >= 10]

# Report what matched / missed
matched_names <- names(all_sets)
missed <- setdiff(requested_sets, matched_names)
write_lines(paste("Matched sets:", paste(sort(matched_names), collapse="; ")),
            file.path(out_dir, "SET_MATCH_LOG.txt"))
write_lines(paste("Requested but not exact-matched:", paste(sort(missed), collapse="; ")),
            file.path(out_dir, "SET_MATCH_LOG.txt"), append=TRUE)

# ---------- Run fgsea (in vitro NE vs Epit) ----------
set.seed(1)
rnk_vec = rnk_vec[!duplicated(names(rnk_vec))]
fg <- fgsea(pathways = all_sets, stats = rnk_vec, minSize=10, maxSize=1000)#), nperm=20000)
fg <- fg %>% arrange(padj, desc(NES))
fwrite(fg, file.path(out_dir, "fgsea_invitro_NE_vs_Epit.tsv"), sep="\t")

# Save top enrichment plots for FGFR-related sets
fgfr_like_names <- names(all_sets)[grepl("FGFR", names(all_sets))]
pdf(file.path(out_dir,"fgsea_FGFR_enrichment_plots.pdf"), width=6, height=4)
for(pw in intersect(fgfr_like_names, fg$pathway[fg$padj < 0.1])){
  suppressWarnings(print(plotEnrichment(all_sets[[pw]], rnk_vec) + ggtitle(pw)))
}
dev.off()

# ---------- GSVA (ssGSEA) sample scores on requested sets ----------
vsd_iv <- vst(dds_iv, blind=TRUE)
expr_vst <- assay(vsd_iv)
# convert to SYMBOL for GSVA
ens_map <- data.frame(
  ENS_ORIG = rownames(expr_vst),
  ENS = sub("\\..*$", "", rownames(expr_vst))
)

map2 <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = ens_map$ENS,
  keytype = "ENSEMBL",
  columns = "SYMBOL"
) %>%
  distinct(ENSEMBL, .keep_all = TRUE) %>%
  tidyr::drop_na(SYMBOL)

# merge mapping back to expression
ens_map2 <- inner_join(ens_map, map2, by=c("ENS"="ENSEMBL"))

# reorder to match expr_vst
expr_sym <- expr_vst[ens_map2$ENS_ORIG, , drop=FALSE]
rownames(expr_sym) <- ens_map2$SYMBOL

library(fgsea)
library(msigdbr)
library(dplyr)

# log2FC table from DESeq2
ranks <- res_iv %>%
  filter(!is.na(log2FoldChange)) %>%
  arrange(desc(log2FoldChange)) %>%
  pull(log2FoldChange, name = SYMBOL)


###### please suggest edits for the bits below #######

# =========================================================
# GSEA (fgsea) on mean expression per culture
# =========================================================
message("Running fgsea on culture-level differential expression...")

# Average vst-normalised expression per culture group
#vsd_iv <- vst(dds_iv, blind = TRUE)
#expr_vst <- assay(vsd_iv)
#expr_vst <- expr_vst[rowMeans(expr_vst) > 0, ]

# Map Ensembl to SYMBOL
#ens_map <- tibble(ENSEMBL = rownames(expr_vst)) %>%
#  mutate(ENSEMBL_clean = sub("\\..*$", "", ENSEMBL)) %>%
#  left_join(
#    AnnotationDbi::select(org.Hs.eg.db, keys = unique(.$ENSEMBL_clean),
#                          keytype = "ENSEMBL", columns = "SYMBOL") %>%
#      distinct(ENSEMBL, .keep_all = TRUE),
#    by = c("ENSEMBL_clean" = "ENSEMBL")
#  ) %>%
#  filter(!is.na(SYMBOL))

#expr_sym <- expr_vst[ens_map$ENSEMBL, , drop = FALSE]
#rownames(expr_sym) <- ens_map$SYMBOL

# Average expression across replicates per group
#meta_iv <- meta_iv %>% mutate(group2 = factor(group2, levels = c("Epit", "NE")))
#expr_group_mean <- sapply(levels(meta_iv$group2), function(gr) {
#  rowMeans(expr_sym[, meta_iv$sample_id[meta_iv$group2 == gr], drop = FALSE])
#})
#colnames(expr_group_mean) <- levels(meta_iv$group2)

# Rank genes by NE vs Epit fold change
#lfc <- expr_group_mean[, "NE"] - expr_group_mean[, "Epit"]
#rnk_vec <- sort(setNames(lfc, rownames(expr_group_mean)), decreasing = TRUE)

# Run fgsea
#set.seed(1)
#all_sets = all_sets[!duplicated(names(all_sets))]
#fg <- fgsea(pathways = all_sets, stats = rnk_vec, minSize = 10, maxSize = 1000, nperm = 20000)
#fg <- fg %>% arrange(padj, desc(NES))
#fwrite(fg, file.path(out_dir, "fgsea_invitro_NE_vs_Epit.tsv"), sep = "\t")

# =========================================================
# Visualisation and summaries (improved)
# =========================================================

library(ggrepel)

# Volcano-style summary of enrichment results
fgfr_like_names <- names(all_sets)[grepl("FGFR", names(all_sets), ignore.case = TRUE)]
fg$FGFR_related <- ifelse(fg$pathway %in% fgfr_like_names, "FGFR", "Other")

top_labels <- fg %>%
  arrange(padj) %>%
  slice_head(n = 10) %>%
  pull(pathway)

p_volcano <- fg %>%
  mutate(sig = padj < 0.05) %>%
  ggplot(aes(x = NES, y = -log10(padj), colour = FGFR_related)) +
  geom_point(aes(alpha = sig), size = 2.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = c("FGFR" = "#b2182b", "Other" = "grey40")) +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.5), guide = "none") +
  geom_text_repel(
    data = subset(fg, pathway %in% top_labels | pathway %in% fgfr_like_names),
    aes(label = pathway),
    size = 1,
    max.overlaps = 15,
    box.padding = 0.3,
    segment.size = 0.2
  ) +
  theme_classic(base_size = 12) +
  labs(
    x = "Normalised enrichment score (NES)",
    y = expression(-log[10]("FDR")),
    title = "Pathway enrichment (NE vs Epit)"
  )

ggsave(file.path(out_dir, "fgsea_volcano_NE_vs_Epit.pdf"), p_volcano, width = 8, height = 6)

# =========================================================
# FGFR enrichment plots (with NES and padj labels)
# =========================================================
library(grid)
library(ggplotify)

fgfr_plot_file <- file.path(out_dir, "fgsea_FGFR_enrichment_plots.pdf")

# collect FGFR pathways (allow all padj < 1 for completeness)
fgfr_hits <- intersect(
  names(all_sets)[grepl("FGFR", names(all_sets), ignore.case = TRUE)],
  fg$pathway[fg$padj < 1]
)

if (length(fgfr_hits) > 0) {
  pdf(fgfr_plot_file, width = 6, height = 4)
  for (pw in fgfr_hits) {
    try({
      # extract NES & padj from fg table
      stat_row <- fg %>% filter(pathway == pw)
      nes_val  <- round(stat_row$NES, 2)
      padj_val <- signif(stat_row$padj, 3)
      
      # make enrichment plot
      p <- fgsea::plotEnrichment(all_sets[[pw]], rnk_vec, ticksSize = 0.2)
      
      # wrap as ggplot object so grid can render in PDF
      g <- ggplotify::as.ggplot(~print(p))
      
      grid::grid.newpage()
      grid::grid.draw(g)
      
      # add pathway title
      grid::grid.text(
        pw,
        y = 0.96,
        gp = grid::gpar(fontsize = 10, fontface = "bold")
      )
      
      # add NES and FDR label
      grid::grid.text(
        paste0("NES = ", nes_val, "\nFDR = ", padj_val),
        x = 0.97, y = 0.90,
        just = "right",
        gp = grid::gpar(fontsize = 8.5)
      )
    }, silent = TRUE)
  }
  dev.off()
  message("FGFR enrichment plots saved to: ", fgfr_plot_file)
} else {
  message("No FGFR pathways found; skipping FGFR plot PDF.")
}


# =========================================================
# Improved heatmap for top pathways
# =========================================================
library(pheatmap)

top_pw <- head(fg$pathway[order(fg$padj)], 20)
genes_top <- unique(unlist(all_sets[top_pw]))
mat_top <- expr_group_mean[intersect(rownames(expr_group_mean), genes_top), ]
z_mat <- t(scale(t(mat_top)))

# Subset to relevant genes only
annotation_df <- data.frame(Group = colnames(expr_group_mean))
rownames(annotation_df) <- colnames(expr_group_mean)

# Optionally shorten long gene names for clarity
rownames(z_mat) <- stringr::str_trunc(rownames(z_mat), 35, side = "right")

# Custom colour palette
hm_cols <- colorRampPalette(c("#313695", "#ffffbf", "#a50026"))(100)

heatmap_out <- file.path(out_dir, "fgsea_top20_pathway_heatmap.pdf")
pdf(heatmap_out, width = 7, height = 8)
pheatmap::pheatmap(
  z_mat,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  annotation_col = annotation_df,
  show_rownames = TRUE,
  fontsize_row = 6.5,
  fontsize_col = 10,
  color = hm_cols,
  border_color = NA,
  main = "Top 20 enriched pathways (NE vs Epit)",
  annotation_colors = list(Group = c(Epit = "#4575b4", NE = "#d73027")),
  legend_labels = "Z-score"
)
dev.off()
message("Heatmap saved to: ", heatmap_out)

# =========================================================
# FGFR summary table
# =========================================================

top_fgfr <- fg %>%
  filter(grepl("FGFR", pathway, ignore.case = TRUE)) %>%
  arrange(padj) %>%
  transmute(pathway, NES, padj = signif(padj, 3))
fwrite(top_fgfr, file.path(out_dir, "fgsea_FGFR_summary.tsv"), sep = "\t")

message("✔ Done. fgsea results and plots written to: ", out_dir)


fwrite(res_iv, 'data/revisions/GSEA/Deseq_res_table_invitro.csv')



