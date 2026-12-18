# Multi-platform genomic profiles for 90 Asian individuals via low-coverage whole-genome sequencing and four genotyping arrays

This repository contains code used for generating the figures in this manuscript:
> TODO: add citation information here

The data described in the manuscript is a subset of the data originally presented in:
> Ho, P. J., Khng, A. J., Tan, J. H. J., Goy, P.-A. V., Kamila, K. A., Li, Z., Ho, W. K., Tan, I. B. H., Chong, D. Q., Lo, E., Goh, L. L., Wee, H. L., Hartman, M., Dorajoo, R., Bertin, N. & Li, J. Genomic platform specific polygenic risk scores impact breast cancer risk stratification. *Commun. Med.* 6, 41 (2025). https://doi.org/10.1038/s43856-025-01298-4.


## Data access via the European Genome-phenome Archive (EGA)
The data described in the manuscript can be found on the European Genome-phenome Archive ([EGA](https://ega-archive.org)) with the accession numbers below.
- Study [EGAS00001008439](https://ega-archive.org/studies/EGAS00001008439): *Genomic platform specific polygenic risk scores impact breast cancer risk stratification*
  - Dataset [EGAD50000002806](https://ega-archive.org/datasets/EGAD50000002806): *Genotyping data from low-coverage whole genome sequencing (lc-WGS) for 90 Asian individuals*
  - Dataset [EGAD00010002834](https://ega-archive.org/datasets/EGAD00010002834): *Genotyping data from four arrays for 90 Asian individuals (Illumina GDA, Illumina GSA, Illumina OncoArray, and ThermoFisher Axiom)*

See EGA's step-by-step guide for requesting data access [here](https://ega-archive.org/access/request-data/how-to-request-data/). 
Data access is subject to approval by a data access committee ([EGAC00001003639](https://ega-archive.org/dacs/EGAC00001003639)), and requires the completion of a Data Access Agreement (DAA).

### File structure in `data/` directory
The following file structure is assumed for the `data/` directory so that the scripts in the `code/` directory will run correctly. 
Final outputs are saved to the `figures/` directory and shown in subsequent sections of this README.

- `data/genotyping_arrays/`: PLINK 1 binary files from the genotyping arrays dataset ([EGAD00010002834](https://ega-archive.org/datasets/EGAD00010002834))
- `data/demographics.csv`: CSV containing demographic information for N = 90 participant samples, downloaded from either dataset ([EGAD50000002806](https://ega-archive.org/datasets/EGAD50000002806), [EGAD00010002834](https://ega-archive.org/datasets/EGAD00010002834))
- `data/control_replicate_IDs.txt`: supplied to `plink --remove` to exclude control cell line replicates from all analysis
- `data/PCA_1000G/`: "2016-05-05 primary release (build 37, 2504 samples)" from the [1000G Phase 3 PLINK 2.0 resource](https://www.cog-genomics.org/plink/2.0/resources#phase3_1kg)
- `data/radmixture_datasets/`: Dodecad K7b reference dataset from the [radmixture github]("https://github.com/wegene-llc/radmixture/raw/master/data")

```
├── code/
├── figures/
└── data/
    ├── genotyping_arrays/
    │   ├── Axiom_genotyped.bed, Axiom_genotyped.bim, Axiom_genotyped.fam
    │   ├── GDA_genotyped.bed, GDA_genotyped.bim, GDA_genotyped.fam
    │   ├── GSA_genotyped.bed, GSA_genotyped.bim, GSA_genotyped.fam
    │   └── OncoArray_genotyped.bed, OncoArray_genotyped.bim, OncoArray_genotyped.fam
    ├── PCA_1000G/
    │   ├── phase3_corrected.psam
    │   ├── all_phase3.pgen.zst
    │   └── all_phase3.pvar.zst
    ├── radmixture_datasets/
    │   ├── K7b.7.F.RData
    │   └── K7b.alleles.RData
    ├── demographics.csv
    └── control_replicate_IDs.txt
```

## Software versions  
Code in this repository was developed with the following software:
- R version 4.2.3 ("Shortstop Beagle")
- PLINK 1.9 (PLINK v1.9.0-b.7.11 64-bit, 19 Aug 2025)
- PLINK 2.0 (PLINK v2.0.0-a.6.29 64-bit, 28 Nov 2025)

The `renv` R package is used for dependency management. 
All packages and versions used are recorded in [`renv.lock`](renv.lock).
You can install required R packages by cloning this repository and running `renv::restore()`. 
See [package vignette](https://cran.r-project.org/web/packages/renv/vignettes/renv.html) for more information.


## Ancestry contributions of sample
### PCA with 1000G super-populations as reference
See [`01-PCA_1000G_superpopulation.sh`](code/01-PCA_1000G_superpopulation.sh).

> **Figure 1: PCA plots comparing genetic data of samples to super-populations in the 1000 Genomes Project**  
> Using PLINK 1.9, SNP data from the Illumina Infinium Global Diversity Array v1.0 (GDA, GRCh37) with call rate above 0.95, minor allele frequency above 0.01, and Hardy-Weinberg equilibrium p-value above 1e-7 was extracted for all samples. The same SNPs were extracted from the 1000G Phase 3 2016-05-05 primary release (build 37). SNPs in linkage disequilibrium (r2 > 0.2, window size 50, step size 5) and related samples (identity-by-descent proportion > 0.2) were removed. After removing 5,502 non-autosomal SNPs, PCA was conducted on 260,311 variants for 2,542 individuals (90 participants; 2,452 1000G).  
> **(a, b)** Principal components analysis (PCA) plots comparing the first PC (PC1) to PC2 and PC3 respectively. Self-reported ethnic groups for samples and super-population for data from the 1000 Genomes Project (1000G) are indicated by colour and shape.  
> **(c, d)** Magnified views of (a) and (b) respectively to show only the East Asian and South Asian 1000G super-populations. Samples mostly fall along this continuum.  
> ![figure 1](figures/fig1-pca_ancestry_1000g_superpop.png)

### Admixture analysis with Dodecad K7b dataset
See [`02-admixture_analysis.R`](code/02-admixture_analysis.R).

> **Figure 2: Admixture analysis of ancestry contributions in participant samples (N = 90)**  
> The proportion of ancestry contributions from each population in the Dodecad K7b dataset is shown as a stacked bar plot, with each bar representing one sample. Samples are grouped by self-reported ethnic groups and ordered by ancestry contributions. The Dodecad K7b dataset was selected as it included reference ancestries which were more specific to Eurasia. Admixture analysis was conducted using the `radmixture` R package. Self-reported ethnic groups have appreciable differences in ancestry contributions, but all samples are mostly East/South/West Asian.  
> ![figure 2](figures/fig2-admixture_dodecad_k7b.png)


## Quality control metrics for genotyping array data
See [`03-genotyping_array_QC_metrics.sh`](code/03-genotyping_array_QC_metrics.sh).

> **Figure 3: Histogram of minor allele frequencies for each genotyping array**  
> Minor allele frequency among the 90 participant samples was calculated for variants directly genotyped by each array, using the `--freq` function in PLINK 1.9. The number of variants is shown on the y-axis. Variants with low MAF are typically excluded from downstream analysis due to the limitations of detecting "rare" variants with genotyping arrays. Variants with MAF below 0.01, the threshold applied in the original publication, are shown in red.  
> ![figure 3](figures/fig3-minor_allele_freq.png)

> **Figure 4: Histogram of sample-level call rates for each genotyping array**  
> Sample-level call rate among the 90 participant samples was calculated for variants directly genotyped by each array, using the `--missing` function in PLINK 1.9. The number of samples is shown on the y-axis. All samples had call rates above 0.97 across the arrays, indicating good sample quality. See Supplementary Table 5 for sample-level genotyping call rates in tabular form.  
> ![figure 4](figures/fig4-sample_level_call_rate.png)

> **Figure 5: Histogram of variant-level call rates for each genotyping array**  
> Variant-level call rate was calculated for variants directly genotyped by each array, using the `--missing` function in PLINK 1.9. The number of variants is shown on the y-axis in log-scale. Variants with call rates below 0.95, the threshold applied in the original publication to exclude low quality variants from downstream analysis, are shown in red. Across arrays, almost all variants had high call rates exceeding this threshold.  
> ![figure 5](figures/fig5-variant_level_call_rate.png)


## Cross-platform genotype concordance
See code for genotype concordance analysis in `code/04-concordance`. Subfolders and scripts are sequentially numbered in order of execution.

> **Figure 6: Histogram of variant-level concordance from pairwise cross-platform comparison of genotypes**  
> Genotype concordance was computed for each overlapping variant across 90 participant samples, pairwise among the genomic platforms. Variant-level genotype concordance = total concordant genotypes for the variant / total samples successfully genotyped. A variant-level concordance of 100% is ideal and indicates that a given variant is concordant across all samples evaluated. Conversely, a variant-level concordance of 0% indicates that for all samples in which a given variant was successfully genotyped on both platforms, genotype calls differed between the two platforms. A histogram is shown for each pair of genomic platforms, with variant-level genotype concordance on the x-axis and the proportion of unique overlapping variants in each bin on the y-axis.  
> ![figure 6](figures/fig6-variant_level_concordance.png)

> **Table 1: Pairwise cross-platform genotype concordance in participant samples (N = 90)**  
> All values in this table were extracted from `data/concordance/<platform1>_<platform2>_summary.csv` output by the final script in this directory, [`02-comapre_calls.R`](code/04-concordance/04-compare_calls/02-compare_calls.R). 
> The columns in the table are listed below along with the `desc` for the corresponding entry in the concordance summary output.  
> - *Number of unique overlapping variants*: "Total overlapping variants (final successful matches)"
> - *Total valid comparisons*: "Total valid comparisons"
> - *Total discordant genotypes*: "Total discordant"
> - *Total concordant genotypes*: "Total concordant"
> - *Overall genotype concordance (%)*: "Total concordance rate (%)"
> - Aggregate statistics for *Variant-level concordance (%)*: "Variant-level concordance (%), <median|Q1|Q3|mean|SD>"
> - *$N_{100}$*, number of variants with genotypes consistent in both platforms for all samples (i.e. variant-level concordance = 100%): "Variant-level concordance (%), N_100"
