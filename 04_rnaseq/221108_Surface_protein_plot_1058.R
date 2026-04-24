# Paul Schwerd-Kleine 11.08.2022
# Get a plot of differential protein expression of surface markers of IBC1058

setwd("/Users/Paul/Documents/03_Bioinformatics/IBC1058/IBC1058_RNAseq_results")
library(limma)
library(data.table)
library(tidyverse)



protres_epcam <- read.csv("results_tables/results_protein_epcam.csv", row.names = 1)
protres_epcam <- protres_epcam %>% filter(rownames(protres_epcam) != "NA.")


surface_protein_atlas <- read_csv("surface_proteins/surface_proteins_CSPA.csv") %>% filter(`CSPA category` == "1 - high confidence")

surfaceome <- protres_epcam[row.names(protres_epcam) %in% surface_protein_atlas$`ENTREZ gene symbol`,]

surfaceome <- surfaceome[order(surfaceome$logFC, decreasing = T), ]
surfaceome


EnhancedVolcano::EnhancedVolcano(surfaceome,
                lab = row.names(surfaceome),
                selectLab = c('EPCAM','ERBB2', "NCAM1"),
                x = 'logFC',
                y = 'adj.P.Val',
                xlab = bquote(~Log[2]~ 'fold change'),
                pCutoff = 0.05,
                FCcutoff = 2,
                #  pointSize = 5.0,
                pointSize = 1,#c(ifelse(row.names(respnLFC) %in% c("EPCAM","ERBB2$"), 8, 1)),
                labSize = 3,
                colAlpha = 1,
                legendPosition = 'right',
                legendLabSize = 12,
                legendIconSize = 5.0,
                drawConnectors = TRUE,
                widthConnectors = 0.75,
                maxoverlapsConnectors = 5,
                title = "Proteome filtered by known surface proteins"
)

ggsave("plots/221108_surface_protein_vulcano.png")
