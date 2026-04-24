# IBC1058 — Analysis code

Code accompanying the IBC1058 publication. This repository contains the scripts
used to generate the figures and analyses in the paper. Raw sequencing data,
large processed files, and output figures are not included here and should be
obtained from the data repositories cited in the manuscript (e.g. GEO, EGA,
Zenodo).

## Repository layout

```
.
├── 01_genomics/                 # WGS SNV/indel analysis (figure waterfalls, phylogeny, upset, VEP, bam-readcounts, vcf2maf)
├── 02_copy_number/              # TaqMan CNV analysis and plots
├── 03_ampliconarchitect/        # AmpliconArchitect run notes and extracted CN segments
├── 04_rnaseq/                   # Bulk RNA-seq: DESeq2, limma, GSEA, NEUROD1 targets, plot_counts
│   ├── NEUROD1/                 # NEUROD1 consensus target gene analysis
│   └── drug-target-gsea/        # dpGSEA drug-target enrichment (biocarta + L1000/CMap)
├── 05_atac/                     # ATAC-seq: nf-core/atacseq config, DiffBind, HOMER motifs, deepTools matrices/heatmaps, peak analyses
│   └── atac_src_server/         # Scripts originally run on the compute cluster
├── 06_ccle_drug_sensitivity/    # CCLE/DepMap + PRISM drug-sensitivity analyses (NEUROD1, NCAM1)
├── 07_manta_sv/                 # Manta structural-variant workflow notes
└── 08_revisions/                # Scripts added during manuscript revisions (oncoplot, GSEA, miRNAs, expression plots)
```

## Analysis summary

### 01_genomics — whole-genome sequencing, SNVs/indels

- Variants called with Strelka2 (paired tumour/normal) and annotated with VEP
  (`vep/221019_run_vep.sh`). Allele counts re-computed with `bam-readcount`
  (`bam-readcounts/run_bam-readcounts.sh`) at the union of all functional loci.
- VCFs converted to MAF with `vcf2maf_local.pl` via `vcf2maf_ibc1058.sh`.
- Figure scripts:
  - `00_fig_waterfallplots1058.R` — SNV waterfall (trunk / subclonal).
  - `00_fig_phylogeny1058.R` — phylogenetic tree from SNP union matrix.
  - `00_fig_upsetplot.R` — SNV sharing across samples.

### 02_copy_number — TaqMan CNV

- `230120_taqman_analysis.R` reads the TaqMan qPCR data in `data/` and produces
  the MYCN / ERBB2 copy-number boxplots.

### 03_ampliconarchitect

AmpliconArchitect was run on each culture / tumour sample with default
parameters using the WGS BAM files and the CNVkit segmentation as seeds. Per-
sample CN segments around the ERBB2 locus are included for reproducibility in
`cnsegments_erbb2/`.

### 04_rnaseq — bulk RNA-seq

Upstream alignment/quantification was performed with nf-core/rnaseq. Raw
counts and TPM tables are not tracked here (see `copy_raw_data_1058.sh` for
the server paths used in-house; published tables are on GEO).

- `220426_IBC1058_RNAseq_analysis_3_replicates.R` — DESeq2 differential
  expression across the NE / EPI contrasts.
- `221010_limma_analysis.R` — limma fits used for GSEA input and for
  RNA–protein integration (`221010_integration_rna_prot.R`).
- `221104_GSEA.R` — fgsea against Hallmark + neuroendocrine signatures
  (`230227_prostateNE_signature.csv`, `230227_neuroendocrine_tumor_geneset.json`).
- `221102_plot_counts_*.R`, `221108_Surface_protein_plot_1058.R`,
  `231121_plot_counts_homer_tops.R`, `241113_plot_counts_nmyc_cmyc.R` — locus-
  level DESeq2 count plots used across the figures.
- `NEUROD1/240206_NeuroD1_targets.R` — builds a consensus NEUROD1 target set
  from the Pataskar et al. ChIP-seq signatures and intersects it with the
  differential-expression output.
- `drug-target-gsea/` — dpGSEA (Connectivity Map / L1000) drug-target
  enrichment against the per-contrast limma top tables
  (`run-drugGSEA_1058.sh`, `prepare-limma.toptable.R`,
  `plot_dpGSEA_output.R`, `240825-biocarta-gsea.R`,
  `240825-map-drugs-pathways.R`).

### 05_atac — ATAC-seq

- `atac_src_server/230320_nf_atac.sh` — nf-core/atacseq launch script with the
  sample sheet used (`230320_1058_atac_samplesheet.csv`).
- `atac_src_server/230504_atac_postprocessing.R`,
  `230508_plot_deseq_results_from_nfcore.R` — DiffBind / DESeq2 post-processing
  of peak counts with the sample sheet `230505_DiffBind_samplesheet.csv`.
- HOMER motif analysis on NE-gained / NE-lost peaks:
  `230724_create_homer_input.R`, `230810_create_homer_input_hypoaccessible.R`,
  `230810_homer_rank_figure.R`, `231117_find_KDM6A_motif_locations.sh`,
  `231117_homer_genes_DE_heatmaps_tables.R`.
- deepTools matrix / heatmap generation for NE / EPI common peaks at TSS:
  `240723_*heatmap_creation_*.sh`, `240723_*matrix_creation_*.sh`,
  `240723_extract_TSS_from_gtf.{py,ipynb}`.
- Peak / coverage analyses:
  `240105_genome_openness.R`, `240108_reads_per_peak_1058.R`,
  `240715_plot_peaks.R`, `240723_define_atac_peaks.R`,
  `240724_NEEPIcommonpeaks-coverage.R`, `plot_peaks.R`.
- `circdna_paul.config` — nf-core/circdna config used for the circular-DNA
  detection run on the ATAC-seq BAMs.

### 06_ccle_drug_sensitivity

Pan-cancer analysis of NEUROD1-high / NCAM1-high cell lines in CCLE/DepMap
with PRISM Repurposing drug-sensitivity AUCs for ABEMACICLIB, RIBOCICLIB,
AZD4547, and ERDAFITINIB.

- `240523_NEUROD1_CCLE.R`, `240523_NCAM1_CCLE.R` — expression stratification
  and drug-AUC boxplots.

> The DepMap / PRISM CSVs are **not included** — download them from the
> [DepMap portal](https://depmap.org/portal/). See
> [`06_ccle_drug_sensitivity/README.md`](06_ccle_drug_sensitivity/README.md)
> for the exact releases and filenames.

### 07_manta_sv

Structural variants were called with Manta (paired tumour/normal) using the
standard configuration. No custom scripts are required beyond the stock Manta
`configManta.py` → `runWorkflow.py` invocation against the WGS BAM files.
VCF outputs feed into downstream figure generation.

### 08_revisions — revision-round analyses

Scripts added in response to reviewer comments (dated 2025-09 → 2025-10):

- `250915_revisions.R`, `251001_RNAseq_metadata.R` — metadata curation.
- `251001_oncoplot.R`, `251007_oncoplot_FGF.R` — maftools oncoplots (full and
  FGF-focused).
- `251007_GSEA.R` — revised GSEA.
- `251007_expression_plots.R` — additional expression panels.
- `251011_miRNAs.R` — miRNA expression analysis.

## Requirements

- R (≥ 4.2) with: DESeq2, limma, edgeR, fgsea, maftools, ggplot2, tidyverse,
  ComplexHeatmap, DiffBind, ChIPseeker, VennDiagram, UpSetR.
- Python (≥ 3.9) with: pandas, numpy, gtfparse (for the TSS-extraction
  notebook).
- Command-line: bcftools, samtools, bam-readcount, VEP, vcf2maf, HOMER,
  deepTools, AmpliconArchitect, Manta, CNVkit.
- Pipelines: nf-core/rnaseq, nf-core/atacseq, nf-core/circdna.

## Data availability

Raw sequencing data and large processed files (BAM, VCF, BigWig, count
matrices) are not included in this repository. See the "Data availability"
section of the manuscript for accession numbers.

## Citation

If you use this code, please cite the accompanying publication.
