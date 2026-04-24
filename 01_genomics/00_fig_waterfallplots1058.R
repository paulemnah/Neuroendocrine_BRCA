# waterfall plots
setwd("/Users/Paul/Documents/03_Bioinformatics/IBC1058/Genomics")
#BiocManager::install("GenVisR")
library(GenVisR)
library(data.table)
library(ggplot2)
library(stringr)
library(TRONCO)
library(tidyverse)
library(ggh4x)

# list vcf files (those containing functional somatic mutations according to ODCF pipeline)
vcfs <- list.files("./vcfs/Functional/", pattern = "*VAF.vcf", full.names = T)
varslst <- as.list(1:length(vcfs))
names(varslst) <- gsub(".*-derived-|-01_buffy-coat1-01_somatic_functional.*|N9SB5N_|_conf_8_to_10.vcf", "", basename(vcfs))

# list maf files as well (previously created with vcf2maf)
mafs <- list.files("./vep_run_on_cluster/vcfs_annotated/mafs/", pattern = "*.maf", full.names = T)
mafslist <- as.list(1:length(mafs))
names(mafslist) <- gsub(".*-derived-|-01_buffy-coat1-01_somatic_functional.*|N9SB5N_|_conf_8_to_10.vcf|_VAF.vcf.maf", "", basename(vcfs))

# read in vcf files, selcting only columns of interest
for (i in 1:length(vcfs)){
varslst[[i]] <-fread(vcfs[i], select = c("#CHROM", "POS", "GENE", "EXONIC_CLASSIFICATION", "TumorVariantFrequency(TVF)"))
}

for (i in 1:length(vcfs)){
  varslst[[i]]$"HGVSp" <- fread(mafs[i], select = c("HGVSp_Short"))
}

for (i in 1:length(vcfs)){
  varslst[[i]][["GENE"]] = gsub("\\(ENST.*","", varslst[[i]][[3]])
}
for (i in 1:length(vcfs)){
  varslst[[i]][[7]] <- names(varslst)[i]
}

# rename the columns of each variants table
for (i in 1:length(vcfs)){
  names(varslst[[i]]) <- c("Chromosome", "Start_Position","gene", "mutation", "VAF", "AA", "sample")
}
for (i in 1:length(vcfs)){
 varslst[[i]][["VAF"]] <- paste0(varslst[[i]][["VAF"]]*100, " %")
}
for (i in 1:length(vcfs)){
  varslst[[i]][["INFO"]] <-paste(varslst[[i]][["gene"]], varslst[[i]][["AA"]], sep = "&")
}  

# bind all variant tables in the varslst row-wise to a single table  
myvars_all <- do.call(rbind, varslst)

# customise the sample labels for better plotting
myvars_all$sample = as.factor(myvars_all$sample)
levels(myvars_all$sample)
myvars_all$sample = recode_factor(myvars_all$sample, culture1 = "Culture +/+", culture2 = "Culture +/-", culture3 = "Culture -/-", tumor11 = "Tumor E", tumor21 = "Tumor N")
myvars_all$sample = fct_relevel(myvars_all$sample, "Tumor N", after = 0)
myvars_all$sample = fct_relevel(myvars_all$sample, "Tumor E", after = 0)


myvars_all$Frequency <- 0
for(r in 1:nrow(myvars_all)){
myvars_all$Frequency[r] <- sum(myvars_all$INFO == myvars_all$INFO[r])
}

myvars_all$mutation[which(myvars_all$mutation == ".")] <- "unknown"
myvars_all = myvars_all[myvars_all$AA != "",]


# select genes occuring at subclonal frequency only 
sub = table(myvars_all$INFO) < 5 & table(myvars_all$INFO) > 1
muts_sub = unique(as.character(myvars_all$INFO[which(myvars_all$INFO %in% names(sub[sub]))]))
sub = table(myvars_all$INFO) < 5
muts_trunk = unique(as.character(myvars_all$INFO[which(myvars_all$INFO %in% names(sub[!sub]))]))


# define colours for the heatmap
colorramp <- colorRampPalette(c("darkred", "orange"))( 9 ) ## (n)
myHierarchy <- data.table("mutation"=c("stopgain", "frameshift deletion", "frameshift insertion", "stoploss", "nonframeshift deletion", "nonsynonymous SNV", "unknown", "splice_region", "rna", "trunk mutations"), color = c(colorramp, "yellow"))


#specify genes to be kept
tronco <- import.MAF("/Users/Paul/Documents/03_Bioinformatics/IBC1058/Genomics/maftools_tronco/1058summarised_maftools.maf", merge.mutation.types = F)
genes_in <- unname(tronco$annotations[which(colSums(tronco$genotypes) >=2 & colSums(tronco$genotypes) < 5), "event"])
genes_trunk <- unname(tronco$annotations[which(colSums(tronco$genotypes) >=2 & colSums(tronco$genotypes) == 5), "event"])



# create an entry for "TRUNK MUTATIONS" to be included in the plot
# trunksmuts <- myvars_all[1:5,]
# trunksmuts$gene = "TRUNK MUTATIONS"
# trunksmuts$mutation = "trunk mutations"
# trunksmuts$sample = unique(myvars_all$sample) 
# trunksmuts$INFO = ""
# 
# genes_in <- c(genes_in, "TRUNK MUTATIONS")
# 
# myvars_all = rbind(myvars_all, trunksmuts)


#plotData <- Waterfall(myvars_all, mutationHierarchy = myHierarchy, plotA = "burden",  coverage = 30e6, sampleOrder = c("tumor11", "tumor21", "culture1", "culture2", "culture3"), labelColumn = "INFO", labelSize = 2,  genes = genes_in,  plotBLayers = theme(axis.title.x = NULL))




#png("./snv_waterfall.png", width = 30, height = 20, units = "cm", res = 600)
#pdf("./figure/snv_waterfall_recurrent.pdf", width = 8, height = 6)
#drawPlot(plotData)
#dev.off()

# plot sub-figure for only trunk mutations
# myvars_all <- myvars_all %>% filter(gene != "TRUNK MUTATIONS")
# plottrunkdata <- Waterfall(myvars_all, mutationHierarchy = myHierarchy, plotA = NULL,  coverage = 30e6, # sampleOrder = c("tumor11", "tumor21", "culture1", "culture2", "culture3"), labelColumn = "VAF", labelSize = # 2,  recurrence = 1,  plotB = "frequency")
# 
# 
# pdf("./figure/snv_waterfall_trunk.pdf", width = 8, height = 6)
# drawPlot(plottrunkdata)
# dev.off()







### get depth of each locus via bam-readcounts (bash tool) ####
#maf = fread("maftools_tronco/1058summarised_maftools.maf")

#loci = data.frame(Chromosome = character(0), Start_Position = character(0), End_Position = character(0), sample = character(0))
loci_all <-  as.data.frame(myvars_all %>% select("Chromosome", "Start_Position"))
loci_all["End_Position"] = loci_all["Start_Position"]
loci_all <- loci_all %>% distinct()
write.table(loci_all, quote = F, row.names = F, col.names = F, file="bam-readcounts/loci/all_loci.txt", sep = "\t" )

### -> run bam-readcounts tool externally on the loci_all table, then continue here ####

#loci_all <-  maf %>% select("Chromosome", "Start_Position", "End_Position", "Hugo_Symbol")
#loci_all <- loci_all %>% distinct()

###### read output ######
all.snps.rc.files = list.files("bam-readcounts/out", pattern = ".*.brc.tsv$", full.names = T)
all.snps.rc = lapply(all.snps.rc.files, read.delim, header = F)
#all.snps.rc = lapply(all.snps.rc.files, fread, header=F, fill = T, select = c("V1", "V2", "V3", "V4"))
names(all.snps.rc) <- gsub(".brc.tsv","",basename(all.snps.rc.files))


read_depth_df <- do.call("rbind", replicate(5, loci_all, simplify = FALSE))
read_depth_df$sample = rep(names(all.snps.rc), each = nrow(loci_all))

# customise the sample labels for better plotting
read_depth_df$sample = as.factor(read_depth_df$sample)
levels(read_depth_df$sample)
read_depth_df$sample = recode_factor(read_depth_df$sample, culture1 = "Culture +/+", culture2 = "Culture +/-", culture3 = "Culture -/-", tumor11 = "Tumor E", tumor21 = "Tumor N")
read_depth_df$sample = fct_relevel(read_depth_df$sample, "Tumor N", after = 0)
read_depth_df$sample = fct_relevel(read_depth_df$sample, "Tumor E", after = 0)



for (r in 1:nrow(read_depth_df)){
  c = unlist(read_depth_df[r,1 ])
  p = unlist(read_depth_df[r,"Start_Position"])
  smpl = unlist(read_depth_df[r,"sample"])
  dpth <- unlist(all.snps.rc[[smpl]] %>% filter(V1 == c & V2 == p) %>% select(V4))
  if(length(dpth) == 0) { dpth = 0}
  read_depth_df[r,"depth"] = dpth
}


myvars_unique <- myvars_all[!duplicated(myvars_all[,c('Start_Position','gene')]),]
myvars_unique <- myvars_unique[myvars_unique$gene != "TRUNK MUTATIONS",]
# add gene names to read_depth_df

for (r in 1:nrow(read_depth_df)){
  c = unlist(read_depth_df[r,1 ])
  p = unlist(read_depth_df[r,"Start_Position"])
  gene = unlist(myvars_unique %>% filter(Chromosome == c & Start_Position == p) %>% select(gene))
  read_depth_df[r,"gene"] = gene
  info = unlist(myvars_unique %>% filter(Chromosome == c & Start_Position == p) %>% select(INFO))
  read_depth_df[r,"INFO"] = info
}

## add mutation status to each row of read_depth df
myvars_all = as.data.frame(myvars_all)
myvars_all$ID = paste(myvars_all$sample, myvars_all$INFO)
read_depth_df$ID = paste(read_depth_df$sample, read_depth_df$INFO)

read_depth_df["Mutation_Status"] = "wild type"

for (r in 1:nrow(read_depth_df)){
  i = read_depth_df[r,"ID"]
  if(i %in% myvars_all$ID) {
    read_depth_df[r,"Mutation_Status"]  = "mutated"
  }
}

read_depth_df <- inner_join(read_depth_df, myvars_all %>% select(c(INFO, Frequency)) %>% distinct(), by = "INFO")
read_depth_df <- read_depth_df[order(read_depth_df$Frequency),]
read_depth_df$INFO = as.factor(read_depth_df$INFO)

vars_depth <- left_join(myvars_all, read_depth_df, by = c("Chromosome", "Start_Position", "gene", "sample","INFO", "ID", "Frequency"))

#### use ggplot to draw the plot instead

library(ggplot2)
library(tidyverse)



# get sub dataframes for plotting mutations in all samples vs only subclonal mutations
myvars_sub = vars_depth %>% filter(INFO %in% muts_sub)

myvars_trunk = vars_depth %>% filter(INFO %in% muts_trunk)

read_depth_df_sub = read_depth_df %>% filter(INFO %in% muts_sub)
read_depth_df_trunk = read_depth_df %>% filter(INFO %in% muts_trunk)

#myvars_sub$INFO <- reorder(myvars_sub$INFO,myvars_sub$INFO,FUN=length, decreasing = T)
#mutate(myvars_sub$INFO = fct_reorder(myvars_sub$INFO, myvars_sub$INFO, .fun='length' ))


# add an entry for trunk mutations to be plotted as the first row of the subclonal plot

# trunksmuts <- myvars_sub[1:5,]
# trunksmuts$INFO = "TRUNK MUTATIONS"
# trunksmuts$mutation = "trunk mutations"
# trunksmuts$sample = unique(myvars_sub$sample)
# trunksmuts$VAF = ""
# trunksmuts$Frequency = 5
# trunksmuts$depth = ""
# myvars_sub = rbind(myvars_sub, trunksmuts)

myvars_sub = myvars_sub[order(myvars_sub$Frequency),]
myvars_sub$INFO = factor(myvars_sub$INFO, levels = unique(myvars_sub$INFO))


# trunksmuts <- read_depth_df_sub[1:5,]
# trunksmuts$INFO = "TRUNK MUTATIONS"
# trunksmuts$sample = unique(myvars_sub$sample)
# trunksmuts$Frequency = 5
# trunksmuts$depth = ""
# read_depth_df_sub = rbind(read_depth_df_sub, trunksmuts)

read_depth_df_sub = read_depth_df_sub[order(read_depth_df_sub$Frequency),]
read_depth_df_sub$INFO = factor(read_depth_df_sub$INFO, levels = unique(read_depth_df_sub$INFO))


#myvars_sub$INFO = gsub(pattern = " ", replacement = "~\t", x = myvars_sub$INFO)
#myvars_sub$INFO = lapply(myvars_sub$INFO, as.expression)


#xlabels = c("Culture ++", "Culture +-", "Culture --", "Tumour EP", "Tumour NE")


myplot = ggplot(myvars_sub, aes(x = sample, y = INFO)) + 
  geom_tile(stat="identity", data = read_depth_df_sub, aes(x = sample, y = INFO, fill=Mutation_Status)) +
  scale_fill_manual(values=c("#D01B1B", "#e7f9ff"), name = "Mutation Status") +
  geom_text(aes(label=VAF), nudge_x = -0.15,  size=2) + 
  geom_text(data = read_depth_df_sub, aes(x = sample, y = INFO, label=depth), nudge_x = 0.15,  size=2)  + 
  theme_void() + 
  labs(x = NULL, y = NULL, title = NULL, legend = "Mutation Status") + 
  theme(legend.key.size = unit(0.3, 'cm'), #change legend key size
        legend.key.height = unit(0.3, 'cm'), #change legend key height
        legend.key.width = unit(0.3, 'cm'), #change legend key width
        legend.title = element_text(size=8)) +
  theme(axis.text.y = element_text(size = 6)) + 
  guides(y = guide_axis_nested(delim = "&")) +
  theme(
    axis.text.y.left = element_text(margin = margin(r = 5, l = 5)),
    ggh4x.axis.nesttext.y = element_text(margin = margin(r = 5, l = 5)),
    ggh4x.axis.nestline = element_blank()
  ) +
  theme(axis.text.x = element_text(size = 8)) +
  theme(legend.position = "bottom")

myplot



pdf("./figure/snv_ggwaterfall_subclonal.pdf", width = 6, height = 6)
myplot
dev.off()
 
pdf("./figure/snv_ggwaterfall_trunk.pdf", width = 6, height = 6)
ggplot(myvars_trunk, aes(x = sample, y = INFO)) + 
  geom_tile(stat="identity", data = read_depth_df_trunk, aes(x = sample, y = INFO, fill=Mutation_Status)) +
  scale_fill_manual(values=c("#D01B1B", "#e7f9ff"), name = "Mutation Status") +
  geom_text(aes(label=VAF), nudge_x = -0.15,  size=2) + 
  geom_text(data = read_depth_df_trunk, aes(x = sample, y = INFO, label=depth), nudge_x = 0.15,  size=2)  + 
  theme_void() + 
  labs(x = NULL, y = NULL, title = NULL, legend = "Mutation Status") + 
  theme(legend.key.size = unit(0.3, 'cm'), #change legend key size
        legend.key.height = unit(0.3, 'cm'), #change legend key height
        legend.key.width = unit(0.3, 'cm'), #change legend key width
        legend.title = element_text(size=8)) +
  theme(axis.text.y = element_text(size = 6)) + 
  guides(y = guide_axis_nested(delim = "&")) +
  theme(
    axis.text.y.left = element_text(margin = margin(r = 5, l = 5)),
    ggh4x.axis.nesttext.y = element_text(margin = margin(r = 5, l = 5)),
    ggh4x.axis.nestline = element_blank()
  ) +
  theme(axis.text.x = element_text(size = 8)) +
  theme(legend.position = "bottom")
dev.off()




