import pandas as pd

def extract_tss_from_gtf(gtf_file, output_file):
    # Read the GTF file
    gtf = pd.read_csv(gtf_file, sep='\t', comment='#', header=None,
                      names=['chromosome', 'source', 'feature', 'start', 'end', 'score', 'strand', 'frame', 'attribute'])

    # Filter for gene features
    genes = gtf[gtf['feature'] == 'gene']

    # Extract TSS
    genes['tss'] = genes.apply(lambda row: row['start'] if row['strand'] == '+' else row['end'], axis=1)

    # Select relevant columns and save to BED format
    tss_bed = genes[['chromosome', 'tss', 'tss', 'attribute']]
    tss_bed.columns = ['chromosome', 'start', 'end', 'attribute']
    tss_bed.to_csv(output_file, sep='\t', header=False, index=False)


# Usage
gtf_file = '~/pshome/reference_genome/gene_annotations/Homo_sapiens.GRCh38.112.gtf'
output_file = '/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/genome_coverage/TSS_coordinates.bed'

extract_tss_from_gtf(gtf_file, output_file)