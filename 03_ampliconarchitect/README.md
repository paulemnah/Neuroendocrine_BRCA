# AmpliconArchitect

AmpliconArchitect (AA) was run on each culture / tumour sample using default
parameters against the WGS BAM files, with CNVkit segmentation used as the
seed intervals. No custom driver scripts are required beyond the standard AA
invocation:

```
AmpliconArchitect.py \
    --bam <sample>.bam \
    --bed <sample>_seeds.bed \
    --out <sample> \
    --ref GRCh38
```

The per-sample CN segments spanning the ERBB2 amplification locus
(chr17:37,150,049-38,200,775) extracted from the AA runs are provided in
`cnsegments_erbb2/` for reproducibility.
