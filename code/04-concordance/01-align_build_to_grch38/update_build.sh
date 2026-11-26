#!/bin/sh

source ~/bash_aliases.sh
echo "Update build using $(plink --version)"

#A script for updating a binary ped file using one of Will's strand files
#NRR 17th Jan 2012

#V2 13th Feb 2012. Added code to retain only SNPs in the strand file

#Required parameters:
#1. The original bed stem (not including file extension suffix)
#2. The strand file to apply
#3. The new stem for output
#Result: A new bed file (etc) using the new stem

#Unpack the parameters into labelled variables
stem=$1
strand_file=$2
outstem=$3
echo Input stem is $stem
echo Strand file is $strand_file
echo Output stem is $outstem

#Cut the strand file into a series of Plink slices
chr_file=$strand_file.chr
pos_file=$strand_file.pos
flip_file=$strand_file.flip

echo Slice the chr file
cat $strand_file | cut -f 1,2 > $chr_file

echo Slice the pos file
cat $strand_file | cut -f 1,3 > $pos_file

echo Slice the flip file
cat $strand_file | awk '{if ($5=="-") print $0}' | cut -f 1 > $flip_file

#Because Plink only allows you to update one attribute at a time, we need lots of temp
#Plink files
# MOD: change temp_prefix and remove temp3
temp_prefix=${outstem}_TEMP_FILE
temp1="${temp_prefix}_1"
temp2="${temp_prefix}_2"

echo "1. Apply the chr AND 2. Apply the pos"
# MOD: combine commands for chr and pos updates
plink --allow-no-sex --bfile $stem --update-chr $chr_file --update-map $pos_file --make-bed --out $temp1

echo "3. Apply the flip"
plink --allow-no-sex --bfile $temp1 --flip $flip_file --make-bed --out $temp2

echo "4. Extract the SNPs in the pos file" # we don't want SNPs that aren't in the strand file
plink --allow-no-sex --bfile $temp2 --extract $pos_file --make-bed --out $outstem

# MOD: keep temp logs from intermediate operations
rm -f $temp_prefix*.bed
rm -f $temp_prefix*.bim
rm -f $temp_prefix*.fam
