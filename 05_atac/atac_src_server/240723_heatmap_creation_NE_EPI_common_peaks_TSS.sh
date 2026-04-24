#!/bin/bash

# Install deepTools if not already installed
# conda install -c bioconda deeptools

# Define your directories
PEAK_DIR="/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/genome_coverage/peak_beds/NE_EPI_common"

# Loop over each peak file
# Define output matrix file name based on the peak file
MATRIX_FILE="${PEAK_DIR}/combined_matrix.gz"
# Define output heatmap file name based on the peak file
HEATMAP_FILE="${PEAK_DIR}/combined_heatmap.pdf"
# Run plotHeatmap
plotHeatmap \
  -m "$MATRIX_FILE" \
  -out "$HEATMAP_FILE" \
  --colorMap RdBu \
  --heatmapHeight 10 \
  --heatmapWidth 8 \
  --refPointLabel Center \
  --samplesLabel "Culture +/+" "Culture +/-" "Culture -/-"
