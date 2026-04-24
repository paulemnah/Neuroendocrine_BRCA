#!/bin/bash

# Install deepTools if not already installed
# conda install -c bioconda deeptools

# Define your directories
BIGWIG_DIR="/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/bwa/merged_replicate/bigwig"
PEAK_DIR="/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/genome_coverage/peak_beds/NE_EPI_common"

# Get list of bigWig files
BIGWIG_FILES=($BIGWIG_DIR/*.bigWig)

# Get list of peak BED files
PEAK_FILES=($PEAK_DIR/*.bed)

# Export variables to make them available in the job's environment
export BIGWIG_FILES
export PEAK_FILES

# Specify all three peak files
# Define output matrix file name based on the peak file
MATRIX_FILE="${PEAK_DIR}/combined_matrix.gz"
# Run computeMatrix
computeMatrix reference-point \
-S ${BIGWIG_FILES[@]} \
-R ${PEAK_FILES[@]} \
--referencePoint center \
-a 2000 -b 2000 \
-o $MATRIX_FILE \
-p max


