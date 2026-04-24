#!/bin/bash

# Install deepTools if not already installed
# conda install -c bioconda deeptools

# Define your directories
PEAK_DIR="/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/genome_coverage/peak_beds/NE_EPI_common"


# Get list of peak BED files
PEAK_FILES=($PEAK_DIR/*.bed)


# Loop over each peak file
for PEAK_FILE in "${PEAK_FILES[@]}"
do
  # Define output matrix file name based on the peak file
  MATRIX_FILE="${PEAK_FILE%.bed}_matrix.gz"
  # Define output heatmap file name based on the peak file
  HEATMAP_FILE="${PEAK_FILE%.bed}_heatmap.pdf"
  # Run plotHeatmap
  plotHeatmap \
    -m "$MATRIX_FILE" \
    -out "$HEATMAP_FILE" \
    --colorMap RdBu \
    --heatmapHeight 10 \
    --heatmapWidth 8 \
    --refPointLabel Center \
    --samplesLabel "Culture +/+" "Culture +/-" "Culture -/-"
done
