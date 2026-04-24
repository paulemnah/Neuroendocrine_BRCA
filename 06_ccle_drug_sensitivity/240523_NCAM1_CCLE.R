

# Check CCLE for NCAM1 expressing cell lines and their drug sensitivities

library(data.table)
setwd('/Users/paulSK/Documents/03_Bioinformatics/IBC1058/240523_CCLE_NCAM1_sensi')


NCAM1 = fread('NCAM1 Expression Public 23Q4.csv')
names(NCAM1)[2] = 'NCAM1_log2TPM+1' 


drugs = c('ABEMACICLIB', 'RIBOCICLIB', 'ERDAFITINIB', 'AZD4547')

# secondary screen is with AUC
drugdata = lapply(drugs, function(x){fread(file = Sys.glob(paste0(x,'*23Q2.csv'))[1])})
#drugdata = lapply(drugs, function(x){fread(file = Sys.glob(paste0(x,'*Secondary Screen).csv'))[1])})
names(drugdata) = drugs

# # add a column with the drug name to each data frame
# drugdata <- mapply(cbind, drugdata, "drug"=drugs, SIMPLIFY=F)

# bind the rows to have a dataframe in a long format
ldrugdata = rbindlist(drugdata, use.names = T, idcol = 'drug')

# check if all sensitivity values are retained
sum(is.na(ldrugdata$`PRISM Repurposing Public 23Q2`))

# add NCAM1 expression 
tmp = dplyr::select(NCAM1, c('Depmap ID', 'NCAM1_log2TPM+1'))
ldrugdata = dplyr::left_join(ldrugdata, tmp, by = 'Depmap ID')

# see if any entries don't have NCAM1 expression
sum(is.na(ldrugdata$`NCAM1_log2TPM+1`))
ldrugdata[which(is.na(ldrugdata$`NCAM1_log2TPM+1`)),]
# drop NAs
ldrugdata = tidyr::drop_na(ldrugdata)

# add binary classification for NCAM1 expression
summary(ldrugdata$`NCAM1_log2TPM+1`)
#define percentile cut-off for NCAM1 negativity
#find cutoff value 
cutoff = quantile(ldrugdata$`NCAM1_log2TPM+1`, 0.75)

#and add binarised column
ldrugdata$NCAM1_bin = ifelse(ldrugdata$`NCAM1_log2TPM+1` > cutoff, 'NCAM1+', 'NCAM1-')

# do the label within each group instead
# Add the new binary label column
library(dplyr)
ldrugdata <- ldrugdata %>%
  group_by(Lineage) %>%
  mutate(
    percentile_75 = quantile(`NCAM1_log2TPM+1`, 0.75, na.rm = TRUE),
    NCAM1_bin_group = ifelse(`NCAM1_log2TPM+1` > percentile_75, "NCAM1+", "NCAM1-")
  ) %>%
  ungroup() %>%
  select(-percentile_75)  # Optionally remove the temporary percentile column

table(ldrugdata$Lineage)

# plot ####

library(ggplot2)
library(ggpubr)

# abbreviate x labels
x.labels <- structure(LETTERS[seq_along(drugs)], 
                      .Names = drugs)
ldrugdata$drug = factor(ldrugdata$drug, levels = drugs)

ggplot(ldrugdata, aes(x = drug, y = `PRISM Repurposing Public 23Q2`, colour = NCAM1_bin_group)) + 
  facet_wrap(facets = vars(Lineage), scales='free') +
  geom_boxplot()+ 
  stat_compare_means( method = 't.test', hide.ns = F, show.legend = F,   label = 'p.signif') +
  scale_shape_manual(name = "Drugs", values = x.labels) + 
  geom_point(aes(shape = drug), alpha = 0) + 
  guides(shape = guide_legend(override.aes = list(size = 5, alpha = 1))) + 
  scale_x_discrete(name = "Drugs", labels = x.labels) +
  theme_pubclean() + 
  theme(legend.position = 'right')

ggsave('NCAM1_log2FC_plot.pdf', width = 15, height = 15)




