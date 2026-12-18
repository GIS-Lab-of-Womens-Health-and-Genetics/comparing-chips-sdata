Map Illumina genotyping array data from GRCh37 to GRCH38 using strand mappings from https://www.chg.ox.ac.uk/~wrayner/strand/


Main script: 01-map_grch38.sh
- ./update_build.sh <plink bfile instem> <strand filepath> <plink bfile outstem> for each Illumina array (GDA, GSA, OncoArray)
- copy data for Axiom array (no mapping needed, already on GRCh38)
- for all PLINK files, change chr encoding to 1-22/X/Y/M with `--output-chr 'M'`


Strand mappings downloaded 15 Dec 2025
- GDA-8v1-0_A1 (TOP): https://www.chg.ox.ac.uk/~wrayner/strand/GDA-8v1-0_A1-b38-strand.zip
- GSA-24v3-0_A2 (TOP): https://www.chg.ox.ac.uk/~wrayner/strand/GSA-24v3-0_A2-b38-strand.zip
- OncoArray-500K-C (SOURCE, forward): https://www.chg.ox.ac.uk/~wrayner/strand/sourceStrand/OncoArray-500K-C-b38.Source.strand.zip


Changes to update_build.sh (original from https://www.chg.ox.ac.uk/~wrayner/strand/update_build.sh) (denoted by # MOD comments)
- update deprecated commands
  - fix `--update-map <filename> + parameter-free --update-chr deprecated.  Use --update-chr <filename> instead.`
  - "You can combine --update-chr, --update-cm, and/or --update-map in the same run."
  - remove `--no-web`
- change temp prefix to match outstem for easier cleanup
- keep intermediate log files for checking
