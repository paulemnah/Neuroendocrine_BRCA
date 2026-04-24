

# integrate results of protein and RNA in a single plot

library(tidyverse)
library(EnhancedVolcano)
library(ggplot2)

protres = read.csv("proteomics_tasneem/221010_proteomics_limma_paul/results_epcam_no_na.csv")

rnares = read.csv("plots/221010_results_rna_deseq.csv")




sum(protres$X %in% rnares$X)

rnasub = rnares[rnares$X %in% protres$X,]
protsub = protres[protres$X %in% rnasub$X,]

protsub = protsub %>% slice(match(rnasub$X, X))
all(rnasub$X == protsub$X)


combined_lfc = data.frame(rnasub$log2FoldChange, protsub$logFC)
colnames(combined_lfc) = c("rna", "prot")
combined_lfc$name = rnasub$X



                
plot(combined_lfc$prot, combined_lfc$rna)
combined_lfc$group = NA
combined_lfc$colour = "black"

combined_lfc$group[combined_lfc$rna >=3 & combined_lfc$prot >= 3] =  "high-high"
combined_lfc$colour[combined_lfc$rna >=3 & combined_lfc$prot >= 3] =  "#808080" 

combined_lfc$group[combined_lfc$rna <=-3 & combined_lfc$prot <= -3] =  "low-low"
combined_lfc$colour[combined_lfc$rna <=-3 & combined_lfc$prot <= -3] = "#FC6666" 

combined_lfc$group[combined_lfc$rna >=3 & combined_lfc$prot <= -3] =  "high-low"
combined_lfc$colour[combined_lfc$rna >=3 & combined_lfc$prot <= -3] = "black"
  
combined_lfc$group[combined_lfc$rna <=-3 & combined_lfc$prot >= 3] =  "low-high"
combined_lfc$colour[combined_lfc$rna <=-3 & combined_lfc$prot >= 3] = "black"
  
hihi <- combined_lfc %>% filter(rna >=3 & prot >= 3)
lolo <- combined_lfc %>% filter(rna <=-3 & prot <= -3)

hilo <- combined_lfc %>% filter(rna >=3 & prot <= -3)
lohi <- combined_lfc %>% filter(rna <=-3 & prot >= 3)

subs = combined_lfc %>% filter(!is.na(combined_lfc$group))

library(data.table)
highlightgenes <- combined_lfc %>% filter(name %in% c("EPCAM", "SYP", "NCAM1", "ERBB2"))

linearmodel = lm(formula = rna ~ prot, data =combined_lfc)
#get intercept and slope value
coeff<-coefficients(linearmodel)          
intercept<-coeff[1]
slope<- coeff[2]
# get rsquare and pvalue

lmp <- function (modelobject) {
  if (class(modelobject) != "lm") stop("Not an object of class 'lm' ")
  f <- summary(modelobject)$fstatistic
  p <- pf(f[1],f[2],f[3],lower.tail=F)
  attributes(p) <- NULL
  return(p)
}

lmp(linearmodel)
rsquared = round(summary(linearmodel)$r.squared, digits = 2)
pval = summary(linearmodel)$coefficients[,4]


e <- ggplot(combined_lfc, aes(prot, rna, color = colour, group_by = group)) +
geom_point(size = 0.5, alpha = 0.3) +
  geom_text_repel(data=subset(combined_lfc, abs(rna) > 7 & abs(prot) > 3), 
                  aes(prot,rna,label=name)) +
  scale_colour_identity() + 
 geom_point(data = subs, aes(x=prot, y=rna)) +
  geom_point(data = highlightgenes, aes(x=prot, y=rna, colour = "darkblue")) +
  geom_text_repel(data=highlightgenes, 
                  aes(prot,rna,label=name, colour = "darkblue")) +
   theme(panel.grid = element_blank()) + 
  theme(panel.background = element_rect(fill= "white", color = "white")) +
  geom_hline(yintercept=0, linetype="dashed", color = "black") + 
  geom_vline(xintercept=0, linetype="dashed", color = "black") + 
  labs(x = "Protein log2-fold change", y = "RNA log2-fold change") +
  geom_abline(intercept = intercept, slope = slope, color="black", linetype="dashed", linewidth=1.5)+
  annotate("text", x=-5, y=10, label= paste0("R^2 = ", rsquared, "\np-value < 2.2e-16"))
  
e

ggsave("figure/04C_rna_protein_scatter_lm.pdf", plot = e, dpi = 900, width = 15*1.5, height = 12*1.5, units = "cm")
