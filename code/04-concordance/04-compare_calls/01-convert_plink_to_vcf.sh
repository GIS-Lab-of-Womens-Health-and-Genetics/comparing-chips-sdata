#!/usr/bin/env bash

plink='TODO/YOUR/PATH/TO/PLINK/plink.exe'
$plink --version

proj_dir=$(realpath "$(dirname $0)/../../..")
cd $proj_dir
echo "Running $0 from $(pwd)"

data_dir="data/geno_update_GRCh38"
out_dir="data/geno_VCF_GRCh38"
mkdir -p $out_dir

$plink --bfile "${data_dir}/Axiom_GRCh38_raw_chrM" --recode vcf-iid bgz --output-chr chrM --allow-extra-chr --out "${out_dir}/Axiom_GRCh38"
$plink --bfile "${data_dir}/GDA_GRCh38_raw_chrM" --recode vcf-iid bgz --output-chr chrM --allow-extra-chr --out "${out_dir}/GDA_GRCh38"
$plink --bfile "${data_dir}/GSA_GRCh38_raw_chrM" --recode vcf-iid bgz --output-chr chrM --allow-extra-chr --out "${out_dir}/GSA_GRCh38"
$plink --bfile "${data_dir}/OncoArray_GRCh38_raw_chrM" --recode vcf-iid bgz --output-chr chrM --allow-extra-chr --out "${out_dir}/OncoArray_GRCh38"
