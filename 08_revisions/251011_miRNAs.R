# ===========================
# miRNA target-set fgsea panel
# ===========================
.libPaths('~/pshome/Rlibs/4.4')

suppressPackageStartupMessages({
  library(msigdbr)
  library(fgsea)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(ggplotify)
  library(grid)
})

# ---- Inputs you may tweak ----
out_dir <- "data/revisions/miRNA/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
pdf_file <- file.path(out_dir, "fgsea_MIR_enrichment_plots.pdf")

# Your DE results (Ne vs Ep). Must contain: gene, logFC, PValue
res <- fread('data/revisions/GSEA/Deseq_res_table_invitro.csv')

res <- res %>%
  rename(
    SYMBOL = 'gene',
    pvalue = 'PValue',
    log2FoldChange = 'logFC'
  )
stopifnot(all(c("gene","logFC","PValue") %in% colnames(res)))

# Ensure gene symbols are uppercase to match MSigDB
res$gene <- toupper(res$gene)

# Rank vector (signed –log10 p). You can swap to stat or t if preferred.
ranks <- res %>%
  mutate(rank_stat = sign(logFC) * -log10(pmax(PValue, .Machine$double.xmin))) %>%
  arrange(desc(rank_stat)) %>%
  { setNames(.$rank_stat, .$gene) }

# ------------------------------
# Load MSigDB C3:MIR gene sets
# ------------------------------
suppressPackageStartupMessages(library(msigdbr))
library(dplyr)
library(stringr)

# ---- Version-safe MIR extraction ----
mir_df <- tryCatch(
  msigdbr(species = "Homo sapiens", category = "C3", subcategory = "MIRDB"),
  error = function(e) {
    message("[info] Subcategory 'MIR' not found; trying 'MIR_Legacy'...")
    tryCatch(
      msigdbr(species = "Homo sapiens", category = "C3", subcategory = "MIR_Legacy"),
      error = function(e2) {
        message("[info] No explicit MIR subcategory. Filtering C3 manually...")
        df <- msigdbr(species = "Homo sapiens", category = "C3")
        # use correct argument depending on your stringr version
        if ("ignore_case" %in% names(formals(stringr::str_detect))) {
          dplyr::filter(df, stringr::str_detect(gs_name, "MIR", ignore_case = TRUE))
        } else {
          dplyr::filter(df, stringr::str_detect(gs_name, "MIR", ignore.case = TRUE))
        }
      }
    )
  }
)

# Inspect what was found
cat("[loaded]", length(unique(mir_df$gs_name)), "MIR-related sets\n")
unique(mir_df$gs_subcat)

# Some MSigDB versions label as "MIR:MIR_Legacy"; if empty, fall back:
if (nrow(mir_df) == 0) {
  mir_df <- msigdbr(species = "Homo sapiens", category = "C3") %>%
    filter(str_detect(gs_subcat, "MIRDB"))
}

# Build pathways list
mir_sets <- split(mir_df$gene_symbol, mir_df$gs_name)

# Intersect with genes present in your ranks to avoid empty sets
mir_sets <- lapply(mir_sets, function(x) intersect(x, names(ranks)))
mir_sets <- mir_sets[lengths(mir_sets) >= 10]  # keep reasonably sized sets

# ---------------
# Run fgsea
# ---------------
set.seed(1)
ranks = ranks[!is.na(ranks)]
ranks = ranks[!duplicated(names(ranks))]

fg <- fgsea(pathways = mir_sets, stats = ranks, minSize = 10, maxSize = 500) %>%
  arrange(padj)

# Helper to find miRNA sets by pattern (robust to naming differences)
find_sets <- function(patterns) {
  ix <- which(Reduce(`|`, lapply(patterns, function(p) str_detect(fg$pathway, p))))
  fg$pathway[ix]
}

# Force-include HER2-relevant miRNAs
force_paths <- unique(c(
  find_sets(c("MIR125", "MIR-125", "MIR125A", "MIR125B")),
  find_sets(c("MIR205", "MIR-205")),
  find_sets(c("MIR331", "MIR-331"))
))

# Add top N significant MIR sets
topN <- head(fg$pathway[fg$padj < 0.10], 12)  # adjust FDR threshold / N as you like

plot_list <- unique(c(force_paths, topN))
plot_list <- plot_list[plot_list %in% names(mir_sets)]
if (length(plot_list) == 0) stop("No MIR target sets passed filters; relax thresholds or check gene IDs.")

# ---------------
# Plot function with NES/padj label
# ---------------
plot_with_label <- function(pw, ranks, fg_res, pathways) {
  # fgsea::plotEnrichment returns a ggplot
  p <- fgsea::plotEnrichment(pathways[[pw]], ranks) +
    theme(plot.title = element_text(size = 10, face = "bold"),
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 8),
          plot.margin = margin(8, 8, 8, 8))
  # Fetch NES & padj
  row <- fg_res[match(pw, fg_res$pathway), ]
  lab <- sprintf("NES = %.2f   FDR = %.2g", row$NES, row$padj)
  p + ggtitle(paste0(pw, "\n", lab))
}

# ---------------
# Save all plots to a single PDF
# ---------------
pdf(pdf_file, width = 6.5, height = 4.8)
for (pw in plot_list) {
  print(plot_with_label(pw, ranks, fg, mir_sets))
}
dev.off()

# ---------------
# Also export a tidy results table for MIR sets of interest
# ---------------
readr::write_tsv(fg %>% filter(pathway %in% plot_list),
                 file.path(out_dir, "fgsea_MIR_selected.tsv"))
