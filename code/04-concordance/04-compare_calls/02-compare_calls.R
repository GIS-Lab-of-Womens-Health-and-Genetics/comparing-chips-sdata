library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)

source("code/04-concordance/concordance_helpers.R")

get_genotype_calls <- function(platform) {
  if (grepl("^lcwgs", platform)) { # lcwgs-*
    array <- strsplit(platform, "-")[[1]][2]
    vcf_filepath <- ifelse(
      is.null(array),
      # lc-WGS data subset by `bcftools view -R data/positions_subset/regions_file.txt`
      "data/lc_wgs/cohort100.positions.vcf.bgz",
      # lc-WGS data subset by `bcftools view -R data/positions_subset/<array>-grch38.txt`
      paste0("data/lc_wgs/cc_lcwgs_subset-", array, ".vcf.gz")
    )
  } else { # Axiom, GDA, GSA, OncoArray
    vcf_filepath <- paste0("data/geno_VCF_GRCh38/", platform, "_GRCh38.vcf.gz")
  }
  vcf_df <- read_vcf(vcf_filepath)
  return(vcf_df)
}

convert_to_alleles <- function(vcf_df, allele_cols = c("A1", "A2")) {
  a0 <- vcf_df[[allele_cols[1]]]
  a1 <- vcf_df[[allele_cols[2]]]
  vcf_df <- vcf_df %>% mutate(
    # replace 0/1 with allele codes, sorted alphabetically
    across(matches("^WHS[0-9]{3}$"), ~ case_when(
      (.x == "./.") ~ NA, # VCF missing genotype call
      (.x == "0/0") ~ paste0(a0, "/", a0),
      (.x == "0/1") | (.x == "1/0") ~ if_else(a0 < a1, paste0(a0, "/", a1), paste0(a1, "/", a0)),
      (.x == "1/1") ~ paste0(a1, "/", a1),
      .default = .x
    ))
  )
  return(vcf_df)
}

merge_genotype_calls <- function(match_key, wgs_calls, geno_calls, sample_ID_list = NULL) {
  # merge lc-WGS with match key
  wgs_merged <- merge(
    match_key,
    wgs_calls,
    by = "match_ID", all.x = TRUE,
    suffixes = c("", ".matched")
  ) %>%
    # flip strand if needed, before converting to alleles
    mutate(across(
      matches(r"(^A[1-2]\.matched$)"),
      function(x) if_else(
        grepl("strand_flip", match_type),
        sapply(x, flip_alleles),
        x
      )
    )) %>%
    convert_to_alleles(allele_cols = c("A1.matched", "A2.matched")) %>%
    select(!matches(r"(^A[1-2]\.matched$)"))

  # convert PLINK genotype calls to alleles
  geno_calls <- geno_calls %>%
    convert_to_alleles(allele_cols = c("A1", "A2")) %>%
    select(!matches("^A[1-2]$"))

  # subset to specified sample_IDs
  if (!is.null(sample_ID_list)) {
    wgs_merged <- wgs_merged %>% select(!matches("^WHS[0-9]{3}$"), all_of(sample_ID_list))
    geno_calls <- geno_calls %>% select(!matches("^WHS[0-9]{3}$"), all_of(sample_ID_list))
  }

  # merge genotyping array calls
  res_merged <- merge(
    wgs_merged, geno_calls,
    by = "ID",
    all.x = TRUE,
    suffixes = c(".wgs", ".geno")
  )

  # reformat to 1 variant X 1 sample per row
  # allele columns: wgs, geno
  res_merged <- res_merged %>%
    pivot_longer(
      matches("^WHS[0-9]{3}"),
      names_sep = "\\.", names_to = c("sample_ID", "platform"),
      values_to = "alleles"
    ) %>%
    pivot_wider(
      names_from = platform,
      values_from = alleles
    ) %>%
    arrange(NUM, sample_ID) %>%
    select(NUM, ID, match_ID, everything())

  return(res_merged)
}

aggregate_concordance <- function(concordance_df, group_cols) {
  agg_res <- concordance_df %>%
    summarise(
      N = n(),
      count = sum(concordant, na.rm = TRUE),
      total = sum(!is.na(concordant)),
      .by = group_cols
    ) %>%
    mutate(
      pct = count / total * 100
    )
  return(agg_res)
}

concordance_main <- function(geno_arr, sample_IDs) {
  match_key <- read.csv(paste0("data/variant_matching/", geno_arr, "-lcwgs_key.csv"))
  # keep only successful matches
  print(table(match_key$match_status))
  match_key <- match_key %>% filter(match_status == "SUCCESS")

  # read lc-WGS genotype calls (GT)
  wgs_calls <- get_genotype_calls(paste0("lcwgs-", geno_arr)) %>%
    mutate(
      match_ID = paste(CHROM, POS, A1, A2, sep = ":"),
      is_SNP = (nchar(A1) == 1) & (nchar(A2) == 1),
      across(matches("^WHS[0-9]{3}$"), function(sample) sub("(:[^:]+){3}", "", sample)) # FORMAT = GT:AD:DP:GQ
    ) %>%
    select(match_ID, A1, A2, is_SNP, matches("^WHS[0-9]{3}$"))
  print(wgs_calls[1:5,1:10])

  # read genotyping array PLINK genotype calls
  geno_calls <- get_genotype_calls(geno_arr) %>%
    select(ID, A1, A2, matches("^WHS[0-9]{3}$"))
  print(geno_calls[1:5,1:10])

  # only calculate genotype concordance for participants
  if (is.null(sample_IDs$participant)) {
    pt_ID <- intersect(colnames(geno_calls), colnames(wgs_calls))
    pt_ID <- pt_ID[grepl("^WHS[0-9]{3}$", pt_ID) & !(pt_ID %in% unlist(sample_IDs))]
    sample_IDs$participant <- pt_ID
  }
  print(length(sample_IDs$participant))

  # merge genotype calls, determine concordance for each sample X variant (row)
  pt_merged <- merge_genotype_calls(
    match_key, wgs_calls, geno_calls,
    sample_ID_list = sample_IDs$participant
  ) %>% mutate(
    concordant = (wgs == geno)
  )
  print(pt_merged[1:5,])
  write.csv(pt_merged, paste0("data/concordance/", geno_arr, "-lcwgs_ALL.csv"), row.names = FALSE)

  # variant-level concordance
  var_concordance <- aggregate_concordance(
    pt_merged, 
    group_cols = pt_merged %>% select(NUM:match_type) %>% colnames()
  ) %>%
    arrange(NUM)
  print(summary(var_concordance))
  write.csv(var_concordance, paste0("data/concordance/", geno_arr, "-lcwgs_variants.csv"), row.names = FALSE)

  # sample-level concordance
  pt_concordance <- aggregate_concordance(pt_merged, group_cols = "sample_ID") %>%
    arrange(pct)
  print(summary(pt_concordance))
  write.csv(pt_concordance, paste0("data/concordance/", geno_arr, "-lcwgs_participants.csv"), row.names = FALSE)
  print(head(pt_concordance)) # sanity check for unexpected drastic differences

  return(list(
    sample_IDs = sample_IDs,
    concordance = pt_merged,
    var_concordance = var_concordance,
    pt_concordance = pt_concordance
  ))
}

# list sample_ID by subject type
sample_IDs <- list(
  withdrawn = paste0("WHS", c(408, 526)),
  ctrl_female = paste0("WHS", c(428, 453, 503, 528)),
  ctrl_male = paste0("WHS", c(427, 452, 502, 527))
)
for (geno_arr in c("Axiom", "GDA", "GSA", "OncoArray")) {
  print(geno_arr)
  res <- concordance_main(geno_arr, sample_IDs)

  sample_IDs <- res$sample_IDs
}
