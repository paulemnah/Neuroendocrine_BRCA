library(tidyverse)
library(data.table)
library(ggpubr)
cnvtaqman = read.table("/Users/Paul/Documents/03_Bioinformatics/IBC1058/copy_number_analysis/data/2023-01-19_Paul_cnv1058_taqman_renamed.csv", sep = ",", header = T)
cnvtaqman$CT = as.numeric(cnvtaqman$CT)

cnvtaqman_mean = cnvtaqman %>%
  group_by(Sample.Name, Target.Name) %>% summarise(meanCT = mean(CT)) %>% drop_na()


cnvtaqman_delta = cnvtaqman %>%
  group_by(Well.Position) %>%
  mutate(dCT = CT - lead(CT, default = NA)) %>% filter(Target.Name != "rnase p ref")  %>% drop_na(dCT)

cnvtaqman_delta$FC = 2^-cnvtaqman_delta$dCT
cnvtaqman_delta$Sample.Name = as.factor(cnvtaqman_delta$Sample.Name)
levels(cnvtaqman_delta$Sample.Name)
cnvtaqman_delta$Sample.Name = forcats::fct_relevel(cnvtaqman_delta$Sample.Name, paste0("Sample ", c(10:14)), after = Inf)
levels(cnvtaqman_delta$Sample.Name)
levels(cnvtaqman_delta$Sample.Name) = c("sorted -- > +-",
                                          "sorted +- > --",
                                          "sorted -- > --",
                                          "sorted +- > +-",
                                          "sorted ++",
                                          "sort + 7days ++",
                                          "sort + 7days +-",
                                          "sort + 7days --",
                                          "sort + 18 days  ++",
                                          "sort + 18 days  +-",
                                          "sort + 18 days  --",
                                          "++ (WGS sort)",
                                        "+- (WGS sort)",
                                        "-- (WGS sort)")


ggplot(cnvtaqman_delta, aes(x=Sample.Name, y = FC, fill=Target.Name)) + 
  geom_boxplot() +theme(axis.text.x = element_text(angle=90, vjust = 0.5, hjust=1))



# reduced dataset
cnvtaqman = read.table("/Users/Paul/Desktop/2023-01-19_Paul_cnv1058_taqman_renamed.csv", sep = ",", header = T) 
cnvtaqman$CT = as.numeric(cnvtaqman$CT)

cnvtaqman = cnvtaqman %>% drop_na(CT)

cnvtaqman_delta = cnvtaqman %>%
  group_by(Well.Position) %>%
  mutate(dCT = CT - lead(CT, default = NA)) %>% filter(Target.Name != "rnase p ref")  %>% drop_na(dCT)

cnvtaqman_delta = cnvtaqman_delta %>% filter(Sample.Name != "Sample 1", Sample.Name != "Sample 2", !Sample.Name %like% "WGS")

cnvtaqman_delta$FC = 2^-cnvtaqman_delta$dCT
cnvtaqman_delta$Sample.Name = as.factor(cnvtaqman_delta$Sample.Name)
levels(cnvtaqman_delta$Sample.Name)



cnvtaqman_delta$Sample.Name = forcats::fct_rev(cnvtaqman_delta$Sample.Name)
cnvtaqman_delta$timepoint = gsub(" \\+\\+|\\+\\+| \\+\\-| \\-\\-", "", cnvtaqman_delta$Sample.Name, perl = T) %>% as.factor() %>% forcats::fct_rev()
cnvtaqman_delta$Population = gsub("sorted |7 days |7 days|18 days ", "", cnvtaqman_delta$Sample.Name)
cnvtaqman_delta$Population = as.factor(cnvtaqman_delta$Population) %>% forcats::fct_rev()
  



#filter only her2
cnvtaqman_erbb2 = cnvtaqman_delta %>% filter(Target.Name == "erbb2")

my_comparisons <- list( c("sorted", "7 days"), c("sorted", "18 days"), c("7 days", "18 days") )


#plot
ggplot(cnvtaqman_erbb2, aes(x=timepoint, y = FC, fill = timepoint)) + 
  geom_boxplot() +geom_point() + facet_wrap(~Population)+ theme(axis.text.x = element_text(angle=90, vjust = 0.5, hjust=1)) + labs(title = "ERBB2", x = element_blank(), y = "Relative copy number")  +  stat_compare_means(method = "t.test", label =  "p.signif", label.x = 1.5, comparisons = my_comparisons) + theme(axis.text.x= element_blank())

ggsave("/Users/Paul/Documents/03_Bioinformatics/IBC1058/copy_number_analysis/230120_cnv_boxplot_1058.pdf", width = 4, height = 4)




#filter only mycn
cnvtaqman_mycn = cnvtaqman_delta %>% filter(Target.Name == "mycn")


#plot
ggplot(cnvtaqman_mycn, aes(x=timepoint, y = FC, fill = timepoint)) + 
  geom_boxplot() +geom_point() + facet_wrap(~Population)+ theme(axis.text.x = element_text(angle=90, vjust = 0.5, hjust=1)) + labs(title = "MYCN", x = element_blank(), y = "Relative copy number")  +  stat_compare_means(method = "t.test", label =  "p.signif", label.x = 1.5, comparisons = my_comparisons) + theme(axis.text.x= element_blank())

ggsave("/Users/Paul/Documents/03_Bioinformatics/IBC1058/copy_number_analysis/230120_cnv_mycn_boxplot_1058.pdf", width = 4, height = 4)

