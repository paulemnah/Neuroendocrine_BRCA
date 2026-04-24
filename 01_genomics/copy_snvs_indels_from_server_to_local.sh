#!/bin/bash

# bash /Users/Paul/Documents/GitHub/bashstuff/copy_snvs_indels_from_server_to_local.sh


# I used this script to copy all the high confidence snv and indel vcf files from the odcf server to a local folder.
# The data was from WGS of CTC cell lines.
# mount fileserver before running the script

array=( "N9SB5N" )



for pid in "${array[@]}"; do
    echo "pid is $pid"
	
	for f in /Users/Paul/dkfzroot/omics/odcf/project/hipo2/hipo_K26K/sequencing/whole_genome_sequencing/view-by-pid/K26K-${pid}/snv_results/paired/*; do
    [[ -d $f ]] || continue
        echo "f is $f"
        nam=$(basename $f)
     #   echo "nam is $nam"
       cp $f/results*/*somatic_functional_snvs_conf_8_to_10.vcf ./vcfs/${pid}_${nam}_somatic_functional_snvs_conf_8_to_10.vcf
       cp $f/results*/*germline_functional_snvs_conf_8_to_10.vcf ./vcfs/${pid}_${nam}_germline_functional_snvs_conf_8_to_10.vcf
       cp $f/results*/*_somatic_snvs_conf_8_to_10.vcf ./vcfs/${pid}_${nam}_somatic_snvs_conf_8_to_10.vcf
    done

    for f in /Users/Paul/dkfzroot/omics/odcf/project/hipo2/hipo_K26K/sequencing/whole_genome_sequencing/view-by-pid/K26K-${pid}/indel_results/paired/*; do
    [[ -d $f ]] || continue
    echo "f is $f"
    nam=$(basename $f)
   # ech$f
     cp $f/results*/*_somatic_functional_indels_conf_8_to_10.vcf ./vcfs/${pid}_${nam}_somatic_functional_indels_conf_8_to_10.vcf
     cp $f/results*/*_germline_functional_indels_conf_8_to_10.vcf ./vcfs/${pid}_${nam}_germline_functional_indels_conf_8_to_10.vcf
done




	
done
