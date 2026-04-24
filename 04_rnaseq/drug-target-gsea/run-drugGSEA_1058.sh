#!/bin/bash

# go to working directory
cd /Users/paulSK/Documents/03_Bioinformatics/IBC1058/IBC1058_RNAseq_results/240824-drug-target-gsea

# run tool

# in the modified_2 version, I replaced a the deprecated pd.append with pd.concat
#python drug_targeting-master/dpGSEA_modified_2.py -tt toptable_1058_epcam.csv -dr drug_targeting-master/pms/L1K_P10.csv -i 1000 -o 1058-dsgsea-results-L1K_P10.tsv
#python drug_targeting-master/dpGSEA_modified_2.py -tt toptable_1058_epcam.csv -dr drug_targeting-master/pms/L1K_P50.csv -i 1000 -o 1058-dsgsea-results-L1K_P50.tsv

# for neuroendocrine
python drug_targeting-master/dpGSEA_modified_2.py -tt toptable_1058_neuroendocrine.csv -dr drug_targeting-master/pms/L1K_P10.csv -i 1000 -o 1058-dsgsea-results-neuroendocrine-L1K_P10.tsv
