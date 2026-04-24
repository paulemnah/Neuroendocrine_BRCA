# Manta structural variant calling

Structural variants were called with [Manta](https://github.com/Illumina/manta)
in paired tumour / normal mode using default settings:

```
configManta.py \
    --normalBam <normal>.bam \
    --tumorBam  <tumor>.bam \
    --referenceFasta GRCh38.fa \
    --runDir MantaWorkflow

MantaWorkflow/runWorkflow.py
```

No custom scripts are required. The resulting `somaticSV.vcf.gz` outputs are
not tracked in this repository (see "Data availability" in the manuscript).
