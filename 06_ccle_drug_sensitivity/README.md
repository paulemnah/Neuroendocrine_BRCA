# CCLE / DepMap drug sensitivity analysis

Pan-cancer analysis of NEUROD1-high / NCAM1-high cell lines using CCLE
expression data and PRISM Repurposing drug-sensitivity AUCs.

## Scripts

- `240523_NEUROD1_CCLE.R` — stratifies DepMap cell lines by NEUROD1 expression
  (top 10 % per lineage) and plots PRISM AUC for ABEMACICLIB, RIBOCICLIB,
  ERDAFITINIB, and AZD4547.
- `240523_NCAM1_CCLE.R` — same analysis using NCAM1 expression.

## Required data (not included)

The input CSVs are redistributed from the Broad Institute
[DepMap portal](https://depmap.org/portal/) and are **not tracked** in this
repository. Download the following files and place them next to the scripts
(or update the `setwd()` / `fread()` paths accordingly):

### Expression (DepMap Public 23Q4)

Download from <https://depmap.org/portal/data_page/?tab=customDownloads>
(select release "DepMap Public 23Q4", data type "Expression Public 23Q4",
then filter by gene):

- `NEUROD1 Expression Public 23Q4.csv`
- `NCAM1 Expression Public 23Q4.csv`
- `SYP Expression Public 23Q4.csv`

### Drug sensitivity (PRISM Repurposing Public 23Q2 + Secondary Screen)

Download from <https://depmap.org/portal/compound/> — search each compound by
name, then under "Sensitivity" export the per-compound CSV:

- ABEMACICLIB (BRD-K33622447) — `PRISM Repurposing Public 23Q2` AUC
- RIBOCICLIB (BRD-K36788280) — `PRISM Repurposing Public 23Q2` AUC
- ERDAFITINIB (BRD-K84868168) — `PRISM Repurposing Public 23Q2` AUC
- AZD4547 (BRD-K28392481) — `PRISM Repurposing Public 23Q2` AUC

Optional (Secondary Screen AUC, used for cross-validation — not required to
reproduce the main figures):

- same four compounds, `Drug sensitivity AUC (PRISM Repurposing Secondary Screen)`

The scripts expect filenames beginning with the drug name (uppercase) so that
`Sys.glob(paste0(drug, '*.csv'))` resolves to the correct file. If DepMap
renames files in a newer release, either keep the original filenames or
adjust the glob pattern in the scripts.

## License

DepMap data is released under CC BY 4.0 — see
<https://depmap.org/portal/terms/> for citation requirements.
