

# IBC 1058 proteomics and RNA limma analysis and integration
setwd("/Users/Paul/Documents/03_Bioinformatics/IBC1058/IBC1058_RNAseq_results")
library(limma)
library(data.table)
library(tidyverse)

protcts = read.csv("proteomics_tasneem/20220301_proteomics_rawdata.csv")
genenames = protcts$Gene_names
genenames <- make.names(genenames, unique = T)
protcts = protcts[,which(colnames(protcts) %like% "IBC1058")]
rownames(protcts) <- genenames


# prefilter
#protcts[is.na(protcts)] <- 0
keep <- rowSums(protcts,na.rm=TRUE) >= 1000
protcts <- protcts[keep,]

culture = as.factor(rep(c( "pospos", "posneg", "negneg"), each=3))
epcam = as.factor(rep(c( "positive", "negative", "negative"), each=3))
design = model.matrix(~0+culture)
colnames(design) = gsub("culture", "", colnames(design))
#colnames(design) = c("neg", "pos")


logprotcts =  log2(protcts+1)
x <- c("pospos-posneg","posneg-negneg","pospos-negneg")






############# all cultures against one another #######################################
contrast_matrix =  makeContrasts(pospos-posneg,posneg-negneg,pospos-negneg , levels = culture)
fit <- lmFit(logprotcts, design = design)
fit <- eBayes(fit)

fit2 = contrasts.fit(fit, contrast_matrix)
fit2 = eBayes(fit2)
topTable(fit2)

res_prot = topTable(fit2,sort="none",n=Inf)
res_prot = drop_na(res_prot)
summary(decideTests(fit2))
write.csv(res_prot, "results_tables/results_protein_all.csv")

contrast_matrix =  makeContrasts(pos - neg, levels = design)
fit2 = contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

plotSA(fit2)
plotMD(fit2)
summary(decideTests(fit2))



fit2$p.value

results = topTable(fit2,sort="none",n=Inf)
results = drop_na(results)
EnhancedVolcano(results,
                lab = row.names(results),
                #  selectLab = c('EPCAM','HER2'),
                x = 'logFC',
                y = 'adj.P.Val',
                xlab = bquote(~Log[2]~ 'fold change'),
                pCutoff = 10e-32,
                FCcutoff = 10.0,
                #  pointSize = 5.0,
                pointSize = 1,#c(ifelse(row.names(respnLFC) %in% c("EPCAM","ERBB2$"), 8, 1)),
                labSize = 5.0,
                colAlpha = 1,
                legendPosition = 'right',
                legendLabSize = 12,
                legendIconSize = 5.0,
                drawConnectors = TRUE,
                widthConnectors = 0.75,
                maxoverlapsConnectors = 5,
                title = "Proteome filtered by RNA"
)



############# EPCAM+ vs EPCAM- ########################################################
design = model.matrix(~0+epcam)
contrast_matrix =  makeContrasts(epcampositive - epcamnegative, levels = design)
fit_epcam <- lmFit(logprotcts, design = design)
fit_epcam <- eBayes(fit_epcam)
fit_epcam = contrasts.fit(fit_epcam, contrast_matrix)
fit_epcam <- eBayes(fit_epcam)
results = topTable(fit_epcam,sort="none",n=Inf)
results = drop_na(results)

#write.fit(fit_epcam, file = "proteomics_tasneem/221010_proteomics_limma_paul/results_epcam.csv")
write.csv(results, file = "results_tables/results_protein_epcam.csv")
