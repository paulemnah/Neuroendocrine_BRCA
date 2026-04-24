
module load homer/4.11


srcpath=/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/src
homerouthypo=/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/homer_hypoaccessible
homerouthyper=/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/homer

# hyper
findMotifsGenome.pl $srcpath/230724_1058_homer_input_NE.txt hg38 $homerouthyper -size 200 -preparsedDir /omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/homer/genome -find $homerouthyper/knownResults/known2.motif > $homerouthyper/NEUROD1/NEUROD1peaklocations.txt
annotatePeaks.pl $srcpath/230724_1058_homer_input_NE.txt hg38 -m $homerouthyper/knownResults/known2.motif > $homerouthyper/NEUROD1/NEUROD1_annotated_peaks.txt


#deep tools
module load deeptools/3.5.1
bigwigpath=/omics/groups/OE0285/internal/p674e/IBC1058/atac_seq/data/out/bwa/merged_replicate/bigwig
bsub -R "rusage[mem=36G]" -q "long" -J "matrix" -n 12 computeMatrix reference-point --referencePoint TSS \
                              -S $bigwigpath/culture01.mRp.clN.bigWig \
                                 $bigwigpath/culture02.mRp.clN.bigWig  \
                                 $bigwigpath/culture03.mRp.clN.bigWig \
                              -R $homerouthyper/NEUROD1/NEUROD1_annotated_peaks_noheader.bed \
                              --beforeRegionStartLength 5000 \
                              --afterRegionStartLength 5000 \
                              -p 12 \
                              --skipZeros -o $homerouthyper/NEUROD1/matrix.mat.gz
                              
plotHeatmap -m $homerouthyper/NEUROD1/matrix.mat.gz \
      -out $homerouthyper/NEUROD1/NEUROD1TSSHeatmap.pdf 