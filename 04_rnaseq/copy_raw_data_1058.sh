#!/bin/bash

# copy IBC1058 RNA seq data from server to local


for f in /Users/Paul/dkfz_root/omics/odcf/project/hipo2/hipo_K26K/sequencing/rna_sequencing/view-by-pid/K26K-N9SB5N/patient-derived-culture*; do
	[[ -d $f ]] || continue
	cp $f/paired/merged-alignment/featureCounts/*.featureCounts.tsv /Users/Paul/Documents/03_Bioinformatics/IBC1058/IBC1058_RNAseq_results/raw_counts/
done
