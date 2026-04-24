# visualise dpGSEA results

# Load necessary libraries
library(ggplot2)

# Read the two CSV files
gsea1 <- fread("1058-dsgsea-results-L1K_P10.tsv")
gsea2 <- fread("1058-dsgsea-results-neuroendocrine-L1K_P10.tsv")

# Multiply NES values of the second dataframe by -1
gsea2$NES <- gsea2$NES * -1

# Combine the two dataframes
combined_gsea <- rbind(gsea1, gsea2)

# Create a new column for the direction (to distinguish the dataframes)
combined_gsea$Direction <- c(rep("Epithelial", nrow(gsea1)), rep("Neuroendocrine", nrow(gsea2)))

# add proper drug annotation without cell lines
combined_gsea$drug = gsub('_.*', '', combined_gsea$drug)

# Create the volcano plot
# Load necessary libraries
library(ggplot2)

# Create the volcano plot
ggplot(combined_gsea_avg, aes(x = avg_NES, y = -log10(ES_p), color = Direction)) +
  geom_point(alpha = 0.7) +
  scale_color_manual(values = c("red", "blue")) +
  theme_minimal() +
  labs(title = "Volcano Plot of GSEA Results",
       x = "Normalized Enrichment Score (NES)",
       y = "-log10(FDR q-value)",
       color = "Direction") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  geom_text(data = subset(combined_gsea, drug %in% c("neratinib", "lapatinib")),
            aes(label = drug),
            vjust = -1.5, color = "black", size = 3)


