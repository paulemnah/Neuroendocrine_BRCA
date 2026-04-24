

# Check CCLE for NEUROD1 expressing cell lines and their drug sensitivities

library(data.table)
setwd('/Users/paulSK/Documents/03_Bioinformatics/IBC1058/240523_CCLE_NEUROD1_sensi')


NEUROD1expr = fread('NEUROD1 Expression Public 23Q4.csv')
names(NEUROD1expr)[2] = 'NEUROD1_log2TPM+1' 


drugs = c('ABEMACICLIB', 'RIBOCICLIB', 'ERDAFITINIB', 'AZD4547')

drugdata = lapply(drugs, function(x){fread(file = Sys.glob(paste0(x,'*.csv'))[1])})
names(drugdata) = drugs

# # add a column with the drug name to each data frame
# drugdata <- mapply(cbind, drugdata, "drug"=drugs, SIMPLIFY=F)

# bind the rows to have a dataframe in a long format
ldrugdata = rbindlist(drugdata, use.names = T, idcol = 'drug')

# check if all sensitivity values are retained
sum(is.na(ldrugdata$`PRISM Repurposing Public 23Q2`))

# add NEUROD1 expression 
tmp = dplyr::select(NEUROD1expr, c('Depmap ID', 'NEUROD1_log2TPM+1'))
ldrugdata = dplyr::left_join(ldrugdata, tmp, by = 'Depmap ID')

# see if any entries don't have NEUROD1 expression
sum(is.na(ldrugdata$`NEUROD1_log2TPM+1`))
ldrugdata[which(is.na(ldrugdata$`NEUROD1_log2TPM+1`)),]
# drop NAs
ldrugdata = tidyr::drop_na(ldrugdata)

# add binary classification for NEUROD1 expression
summary(ldrugdata$`NEUROD1_log2TPM+1`)
#define percentile cut-off for NEUROD1 negativity
#find cutoff value 
cutoff = quantile(ldrugdata$`NEUROD1_log2TPM+1`, 0.9)
#and add binarised column
ldrugdata$NEUROD1_bin = ifelse(ldrugdata$`NEUROD1_log2TPM+1` > cutoff, 'NEUROD1+', 'NEUROD1-')

# do the label within each group instead
# Add the new binary label column
library(dplyr)
ldrugdata <- ldrugdata %>%
  group_by(Lineage) %>%
  mutate(
    percentile_90 = quantile(`NEUROD1_log2TPM+1`, 0.90, na.rm = TRUE),
    NEUROD1_bin_group = ifelse(`NEUROD1_log2TPM+1` > percentile_90, "NEUROD1+", "NEUROD1-")
  ) %>%
  ungroup() %>%
  select(-percentile_90)  # Optionally remove the temporary percentile column

table(ldrugdata$Lineage)

# plot ####

library(ggplot2)
library(ggpubr)

# abbreviate x labels
x.labels <- structure(LETTERS[seq_along(drugs)], 
                      .Names = drugs)
ldrugdata$drug = factor(ldrugdata$drug, levels = drugs)

ggplot(ldrugdata, aes(x = drug, y = `PRISM Repurposing Public 23Q2`, colour = NEUROD1_bin_group)) + 
  facet_wrap(facets = vars(Lineage), scales='free') +
  geom_boxplot()+ 
  stat_compare_means( method = 't.test', hide.ns = F, show.legend = F,   label = 'p.signif') +
  scale_shape_manual(name = "Drugs", values = x.labels) + 
  geom_point(aes(shape = drug), alpha = 0) + 
  guides(shape = guide_legend(override.aes = list(size = 5, alpha = 1))) + 
  scale_x_discrete(name = "Drugs", labels = x.labels) +
  theme_pubclean() + 
  theme(legend.position = 'right')

ggsave('plot.pdf', width = 15, height = 15)




