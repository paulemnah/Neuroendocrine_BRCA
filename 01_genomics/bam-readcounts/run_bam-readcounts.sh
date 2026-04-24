#!/bin/bash

# first mount dkfz drive
#then cd /Users/Paul/Documents/03_Bioinformatics/IBC1058/Genomics/bam-readcounts
# then run 

REFERENCE=/Users/Paul/dkfzroot/omics/groups/OE0285/internal/p674e/reference_genome/hs37d5_PhiX.fa

for f in loci/*; do
[[ -e $f ]] || continue
	echo $f
	f="${f##*/}"
	f=${f%.txt}
	echo $f
	BAMFILE=/Users/Paul/dkfzroot/omics/odcf/project/hipo2/hipo_K26K/sequencing/whole_genome_sequencing/view-by-pid/K26K-N9SB5N/*${f}*/paired/merged-alignment/.merging_0/*.bam
	echo $BAMFILE
	#cp $BAMFILE bams/${f}.bam
	docker run --rm -v /Users/Paul:/Users/Paul -w $(pwd) mgibio/bam-readcount -f $REFERENCE $BAMFILE -l all_loci.txt -w 2 > out/${f}.brc.tsv
done


#docker run --rm -v $(pwd):$(pwd) -w $(pwd) mgibio/bam-readcount -f hs37d5_PhiX.fa bams/tumor11.bam -l loci/tumor11.txt


