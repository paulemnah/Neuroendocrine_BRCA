#!/bin/bash

# run: bash /omics/odcf/analysis/OE0285_projects/CTC/CTC596/src/06_VEP.sh

module load ensembl_tools/76
module load vep/102.0

# vep_cache=/icgc/ngs_share/assemblies/hg19_GRCh37_1000genomes/tools_data/germlineSmVs/VEP/vep_cache #only version 98

vep_cache=/home/p674e/pshome/VEP_p/ensembl-vep/cache
# synonyms=/home/p674e/pshome/VEP_p/ensembl-vep/chr_synonyms.txt 

#i=/omics/odcf/analysis/OE0285_projects/CTC/CTC596/data/tidy/strelka/04_C8_B_cultured_WXS_CTC596/results/variants/somatic.snvs.vcf.gz

fasta=/home/p674e/pshome/reference_genome/hs37d5_PhiX.fa

VCF_PATH=./vcfs_raw
VEP_DIR=./vcfs_annotated

for i in $VCF_PATH/*; do
	echo $i
	[[ -f $i ]] || continue

	## snvs
	bsub -R "rusage[mem=20G]" -q "verylong" -J "vepsnvs_$(basename $i)" /software/vep/102.0/vep --cache --offline --dir_cache $vep_cache --merged --gene_phenotype --hgvs --canonical --fasta $fasta --vcf -i $i -o $VEP_DIR/$(basename $i)_vep.vcf

	##indels
	bsub -R "rusage[mem=20G]" -q "verylong" -J "vepindels_$(basename $i)" /software/vep/102.0/vep --cache --offline --dir_cache $vep_cache --merged --gene_phenotype --hgvs --canonical --fasta $fasta --vcf -i $i -o $VEP_DIR/$(basename $i)_vep.vcf
done


