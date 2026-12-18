#!/usr/bin/env bash

plink='TODO/YOUR/PATH/TO/PLINK/plink.exe'
$plink --version

proj_dir=$(realpath "$(dirname $0)/..")
cd $proj_dir
echo "Running $0 from $(pwd)"

data_dir="data/genotyping_arrays"
out_dir="data/qc_stats"
mkdir -p $out_dir

# Get PLINK statistics
geno_arrs=( "Axiom" "GDA" "GSA" "OncoArray" )
for arr in "${geno_arrs[@]}"; do
  $plink --bfile "${data_dir}/${arr}_genotyped" \
    --remove "data/control_replicate_IDs.txt"\
    --freq --missing --hardy --check-sex \
    --allow-extra-chr \
    --out "${out_dir}/${arr}_stats"
done

# Plot QC stats for all arrays
Rscript "code/plot_QC_stats.R"
