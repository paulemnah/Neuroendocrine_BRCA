#!/bin/bash
#bash /home/p674e/pshome/gitlibrary/bashstuff/vcf2maf/vcf2maf_paul.sh
### load modules

dir=/Users/Paul/Documents/03_Bioinformatics/IBC1058/Genomics/vcfs/Functional
vcf2maf=/Users/Paul/Documents/03_Bioinformatics/IBC1058/Genomics/vcf2maf_local.pl
#module load vep/102.0
#module load samtools/1.12
#module load bcftools/1.12
# module load liftOver/


#vep_cache=/icgc/ngs_share/assemblies/hg19_GRCh37_1000genomes/tools_data/germlineSmVs/VEP/vep_cache/homo_sapiens_vep_97_GRCh37.tar.gz




# perl $dir/vcf2maf.pl --input-vcf $dir/input_vcfs/B5VPJQ_patient-derived-culture1-01_buffy-coat1-01_somatic_functional_snvs_conf_8_to_10.vcf --output-maf $dir/test.vep.maf

find $dir/ -name '*.vcf' -exec $vcf2maf --input-vcf {} --output-maf {}.maf --inhibit-vep --buffer-size 1000 \;

#perl vcf2maf --input-vcf $dir/*.vcf --output-maf $dir/test.vep.maf --vep-path /software/vep/102.0/vep --vep-data /icgc/ngs_share/assemblies/hg19_GRCh37_1000genomes/tools_data/germlineSmVs/VEP/vep_cache/
