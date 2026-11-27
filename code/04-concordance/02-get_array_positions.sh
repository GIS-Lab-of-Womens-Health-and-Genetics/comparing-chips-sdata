#!/usr/bin/env bash

proj_dir=$(realpath "$(dirname $0)/../..")
cd $proj_dir
echo "Running $0 from $(pwd)"

plink='TODO/YOUR/PATH/TO/PLINK/plink.exe'
$plink --version

data_dir="data/geno_update_GRCh38"
out_dir="data/positions_subset"
mkdir -p $out_dir

# get unique GRCh38 variant positions from each array -> bcftools regions file (CHROM POS POS)
awk 'BEGIN{OFS="\t"} {print $1,$4,$4}' data/geno_update_GRCh38/Axiom_GRCh38_raw_chrM.bim | sort | uniq > "${out_dir}/axiom_grch38.txt"
awk 'BEGIN{OFS="\t"} {print $1,$4,$4}' data/geno_update_GRCh38/GDA_GRCh38_raw_chrM.bim | sort | uniq > "${out_dir}/gda_grch38.txt"
awk 'BEGIN{OFS="\t"} {print $1,$4,$4}' data/geno_update_GRCh38/GSA_GRCh38_raw_chrM.bim | sort | uniq > "${out_dir}/gsa_grch38.txt"
awk 'BEGIN{OFS="\t"} {print $1,$4,$4}' data/geno_update_GRCh38/OncoArray_GRCh38_raw_chrM.bim | sort | uniq > "${out_dir}/onco_grch38.txt"

# combine, deduplicate, and sort variant positions
cd "$out_dir"
cat *grch38.txt > concat_all.txt
sort concat_all.txt | uniq -c > count_all.txt
sed -E 's/^\s+[0-9]+\s+//' count_all.txt | sort -k 1,1n -k 1,1 -k 2,2 > regions_file.txt
