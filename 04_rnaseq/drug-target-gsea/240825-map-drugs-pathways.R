
# map drugs to pathways

.libPaths("/Users/paulSK/Documents/03_Bioinformatics/Rlibs/4.3")
library(KEGGREST)


# simple test
drug <- "Aspirin"
kegg_id <- keggFind("drug", drug)

print(kegg_id)  # Check what KEGG returns for this query

if (length(kegg_id) > 0) {
  kegg_id <- names(kegg_id)[1]
  pathways <- keggLink("pathway", kegg_id)
  
  print(pathways)  # Check the pathways associated with this KEGG ID
}





# set working directory
setwd("/Users/paulSK/Documents/03_Bioinformatics/IBC1058/IBC1058_RNAseq_results/240824-drug-target-gsea/")

dpGSEA_out = fread('1058-dsgsea-results-L1K_P10.tsv')
drug_list <- gsub('_.*', '', dpGSEA_out$drug)

write.csv(drug_list, file = 'drugs.csv', quote = F)

#drug_list %>% table()

results <- data.frame(Drug = character(), Pathway = character(), stringsAsFactors = FALSE)

for (drug in drug_list) {
  kegg_id <- keggFind("drug", drug)
  
  # Print the KEGG IDs found to debug
  print(kegg_id)
  
  if (length(kegg_id) > 0) {
    kegg_id <- names(kegg_id)[1]  # Extract the first KEGG ID
    pathways <- keggLink("pathway", kegg_id)
    
    if (!is.null(pathways)) {
      for (pathway in names(pathways)) {
        results <- rbind(results, data.frame(Drug = drug, Pathway = pathway, stringsAsFactors = FALSE))
      }
    } else {
      results <- rbind(results, data.frame(Drug = drug, Pathway = "No Pathway Found", stringsAsFactors = FALSE))
    }
  } else {
    results <- rbind(results, data.frame(Drug = drug, Pathway = "No KEGG ID Found", stringsAsFactors = FALSE))
  }
}

write.csv(results, "kegg_drug_pathways.csv", row.names = FALSE)
