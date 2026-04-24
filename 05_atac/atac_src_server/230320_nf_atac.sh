#!/bin/bash

#  

#conda activate env_nf
module load  nextflow/22.10.7 

cd /omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/

nextflow run nf-core/atacseq --input /omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/230320_1058_atac_samplesheet.csv --outdir /omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/ --genome GRCh38 -profile singularity --read_length 75 -c /omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/circdna_paul.config