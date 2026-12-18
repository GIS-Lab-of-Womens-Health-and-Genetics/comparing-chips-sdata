#!/usr/bin/env bash

update_script=$(realpath "$(dirname $0)/update_build.sh")
echo "Getting update_build.sh from $update_script"

proj_dir=$(realpath "$(dirname $0)/../../..")
cd $proj_dir
echo "Running $0 from $(pwd)"

plink='TODO/YOUR/PATH/TO/PLINK/plink.exe'
$plink --version

data_dir="data/genotyping_arrays"
out_dir="data/geno_update_GRCh38"
mkdir -p $out_dir
strand_dir="data/strand_data" # TODO: download and unzip required strand files

get_out_name() {
  local arr=$1
  echo "${out_dir}/${arr}_GRCh38_raw"
}

echo "Mapping GDA (TOP)"
# GDA-8v1-0_A1 (TOP): https://www.chg.ox.ac.uk/~wrayner/strand/GDA-8v1-0_A1-b38-strand.zip
$update_script "${data_dir}/GDA_genotyped" "$strand_dir/GDA-8v1-0_A1-b38.strand" "$(get_out_name "GDA")"
$plink --bfile "$(get_out_name "GDA")" --output-chr 'M' --make-bed --out "$(get_out_name "GDA")_chrM"

echo "Mapping GSA (TOP)"
# GSA-24v3-0_A2 (TOP): https://www.chg.ox.ac.uk/~wrayner/strand/GSA-24v3-0_A2-b38-strand.zip
$update_script "${data_dir}/GSA_genotyped" "$strand_dir/GSA-24v3-0_A2-b38.strand" "$(get_out_name "GSA")"
$plink --bfile "$(get_out_name "GSA")" --output-chr 'M' --make-bed --out "$(get_out_name "GSA")_chrM"

echo "Mapping OncoArray (SOURCE)"
# OncoArray-500K-C (SOURCE, forward): https://www.chg.ox.ac.uk/~wrayner/strand/sourceStrand/OncoArray-500K-C-b38.Source.strand.zip
$update_script "${data_dir}/OncoArray_genotyped" "$strand_dir/OncoArray-500K-C-b38.Source.strand" "$(get_out_name "OncoArray")"
$plink --bfile "$(get_out_name "OncoArray")" --output-chr 'M' --make-bed --out "$(get_out_name "OncoArray")_chrM"

echo "Copying Axiom (no changes)"
$plink --bfile "${data_dir}/Axiom_genotyped" --allow-extra-chr --output-chr 'M' --make-bed --out "$(get_out_name "Axiom")_chrM"

ls $out_dir
