library(R.utils)
library(dplyr)
library(tidyr)

source("code/04-concordance/concordance_helpers.R")

# define constants
arr_prefix <- c("Axiom", "GDA", "GSA", "OncoArray")
arr_size <- sapply(arr_prefix, function(arr)
  countLines(paste0("data/genotyping_arrays/", arr, "_genotyped.bim"))
)

get_variants <- function(platform) {
  if (grepl("^lc_wgs", platform)) { # lc_wgs-*
    array <- strsplit(platform, "-")[[1]][2]
    vcf_filepath <- ifelse(
      is.null(array),
      # lc-WGS data subset by `bcftools view -R data/positions_subset/regions_file.txt`
      "data/lc_wgs/lcwgs_subset-positions.vcf.gz",
      # lc-WGS data subset by `bcftools view -R data/positions_subset/<array>-grch38.txt`
      paste0("data/lc_wgs/lcwgs_subset-", array, ".vcf.gz")
    )
    variants <- read_vcf(vcf_filepath) %>% select(CHROM, POS, ID, A1, A2)
  } else { # Axiom, GDA, GSA, OncoArray
    bim_filepath <- paste0("data/geno_update_GRCh38/", platform, "_GRCh38_raw_chrM.bim")
    variants <- read.table(
      bim_filepath, header = FALSE,
      col.names = c("CHROM", "ID", "MORGANS", "POS", "A1", "A2")
    )[,c(1, 4, 2, 5, 6)]
    variants$CHROM <- paste0("chr", variants$CHROM)
  }
  variants <- variants %>% mutate(across(everything(), trimws))
  return(variants)
}

get_output_filepaths <- function(plat1, plat2) {
  return(sapply(c("raw", "key", "summary"), function(suffix)
      paste0("data/variant_matching/", plat1, "-", plat2, "_", suffix, ".csv"),
    simplify = FALSE
  ))
}

prep_variants_for_merge <- function(variants, prefix = "", valid_ID = TRUE) {
  if (!valid_ID) {
    # invalid ID, set to default chr:pos:ref:alt format
    variants <- variants %>% mutate(
      ID = paste(CHROM, POS, A1, A2, sep = ":")
    )
  }
  # set variant number within platform
  variants <- variants %>% mutate(NUM = row_number())
  # add column prefix if specified
  if (nchar(prefix) != 0) {
    rename_vec <- c("NUM", "ID")
    names(rename_vec) <- paste0(prefix, rename_vec)
    variants <- variants %>% rename(all_of(rename_vec))
  }
  return(variants)
}

infer_wildcard <- function(variants, allele_cols = c("A1", "A2"), infer_col = "ID") {
  # assume A2 is known, and A1 might be '0'
  # PLINK missing genotype: A1 = 0 if all samples have same genotype (A2 homogeneous)
  # infer wildcard for unknown allele based on chrom/pos/a1/a2 in infer_col
  variants <- variants %>%
    # possible wildcard A1/A2 from based on infer_col (e.g. valid ID)
    separate_wider_regex(
      cols = infer_col,
      patterns = c(
        "(?:[Cc]hr)?[0-9XYM]+.*[-_:][0-9]+[-_:]",
        infer.A1 = "[ATCG]+", "[-_:]?", infer.A2 = "[ATCG]+"
      ),
      too_few = "align_start", cols_remove = FALSE
    ) %>%
    # flip inferred alleles for comparison later
    mutate(
      infer.A1.flip = sapply(infer.A1, flip_alleles),
      infer.A2.flip = sapply(infer.A2, flip_alleles)
    )
  wildcard_allele <- with(variants, case_when(
    # not a wildcard, skip inference
    (get(allele_cols[1]) != '0') ~ NA,
    # ID not in expected format, inference failed
    is.na(infer.A2) | is.na(infer.A2) ~ NA,
    # both alleles missing genotype calls, skip inference (variant will be removed later)
    (get(allele_cols[1]) == '0' & get(allele_cols[2]) == '0') ~ NA,
    # known allele matches infer.A1, wildcard = infer.A2
    (get(allele_cols[2]) == infer.A1) ~ infer.A2,
    # known allele matches infer.A2, wildcard = infer.A1
    (get(allele_cols[2]) == infer.A2) ~ infer.A1,
    # known allele matches infer.A1 flipped, wildcard = infer.A2 flipped
    (get(allele_cols[2]) == infer.A1.flip) ~ infer.A2.flip,
    # known allele matches infer.A2 flipped, wildcard = infer.A1 flipped
    (get(allele_cols[2]) == infer.A2.flip) ~ infer.A1.flip,
    # known allele (A2) matches neither inferred alleles, inference failed
    .default = NA,
  ))
  return(wildcard_allele)
}

validate_matches <- function(matches, platform_suffixes = c(".plat1", ".plat2"), wildcard_cols = c("wildcard.plat1", "wildcard.plat2")) {
  # get original column names: platform = index 1, allele = index 2
  allele_cols <- sapply(c("A1", "A2"), function(a) paste0(a, platform_suffixes), USE.NAMES = FALSE)
  # create temporary wildcard column if not given
  for (pnum in 1:2) {
    if (is.na(wildcard_cols[pnum])) {
      wildcard_cols[pnum] <- paste0("TEMP_wildcard.plat", pnum)
      matches[[wildcard_cols[pnum]]] <- NA
    }
  }

  # set up comparison columns
  valid_matches <- matches %>%
    mutate(
      # boolean indicator: whether genotype calls are missing for both alleles (invalid variant)
      no_alleles.plat1 = (get(allele_cols[1,1]) == '0') & (get(allele_cols[1,2]) == '0'),
      no_alleles.plat2 = (get(allele_cols[2,1]) == '0') & (get(allele_cols[2,2]) == '0'),
      # boolean indicator: whether genotype call is missing for A1 ('0')
      missing_gt.plat1 = (get(allele_cols[1,1]) == '0'),
      missing_gt.plat2 = (get(allele_cols[2,1]) == '0'),
      # boolean indicator: whether inferred wildcard is used (i.e. missing genotype call and valid wildcard), stricter criteria than missing_gt
      valid_infer.plat1 = missing_gt.plat1 & !is.na(get(wildcard_cols[1])),
      valid_infer.plat2 = missing_gt.plat2 & !is.na(get(wildcard_cols[2])),
      # final alleles used for validation
      matching.plat1.a1 = if_else(valid_infer.plat1, get(wildcard_cols[1]), get(allele_cols[1,1])),
      matching.plat1.a2 = get(allele_cols[1,2]),
      matching.plat2.a1 = if_else(valid_infer.plat2, get(wildcard_cols[2]), get(allele_cols[2,1])),
      matching.plat2.a2 = get(allele_cols[2,2])
    )

  # intermediate column for variant allele matching: strand flip
  for (col in c("matching.plat2.a1", "matching.plat2.a2")) {
    flipped_col <- paste0(col, ".flip")
    valid_matches[[flipped_col]] <- sapply(valid_matches[[col]], flip_alleles)
  }

  # matching validity checks
  valid_matches <- valid_matches %>%
    mutate(
      match_res = case_when(
        # no valid variant at same position in plat2
        ((is.na(get(allele_cols[2,1])) & is.na(get(allele_cols[2,2]))) | no_alleles.plat2) ~ "FAIL-position_not_found",
        # both alleles in plat1 are missing genotype calls (PLINK '0')
        no_alleles.plat1 ~ "FAIL-alleles_unspecified",
        # both platforms only have one known allele
        (missing_gt.plat1 & missing_gt.plat2 & (matching.plat1.a2 == matching.plat2.a2)) ~ "SUCCESS-exact_match_GT0",
        (missing_gt.plat1 & missing_gt.plat2 & (matching.plat1.a2 != matching.plat2.a2)) ~ "FAIL-alleles_mismatched_GT0",
        # compare both alleles
        (matching.plat1.a1 == matching.plat2.a1) & (matching.plat1.a2 == matching.plat2.a2) ~ "SUCCESS-exact_match",
        (matching.plat1.a1 == matching.plat2.a2) & (matching.plat1.a2 == matching.plat2.a1) ~ "SUCCESS-allele_swap",
        # compare only known alleles, allow for any wildcard (relaxed criteria: wildcard inference failed for missing genotype call)
        (missing_gt.plat1 & (matching.plat1.a2 == matching.plat2.a1 | matching.plat1.a2 == matching.plat2.a2)) |
          (missing_gt.plat2 & (matching.plat2.a2 == matching.plat1.a1 | matching.plat2.a2 == matching.plat1.a2))
          ~ "SUCCESS-wildcard_any",
        # skip strand flip for non-SNPs
        (nchar(matching.plat1.a1) > 1) | (nchar(matching.plat1.a2) > 1) ~ "FAIL-non_SNP_non_exact",
        # compare alleles and allow for strand flip
        (matching.plat1.a1 == matching.plat2.a1.flip) & (matching.plat1.a2 == matching.plat2.a2.flip) ~ "SUCCESS-strand_flip",
        (matching.plat1.a1 == matching.plat2.a2.flip) & (matching.plat1.a2 == matching.plat2.a1.flip) ~ "SUCCESS-strand_flip_allele_swap",
        # alleles mismatched for variants at same position
        .default = "FAIL-alleles_mismatched"
      )
    )

  # clean up valid matching results
  valid_matches <- valid_matches %>%
    # split match_res into match_status and match_type
    separate_wider_delim(match_res, delim = "-", names = c("match_status", "match_type")) %>%
    # update match_type if wildcard was used for exact match / allele swap / match after flip
    mutate(
      match_type = case_when(
        ((valid_infer.plat1 | valid_infer.plat2) & (match_type %in% c("exact_match", "allele_swap"))) ~ "wildcard_infer",
        ((valid_infer.plat1 | valid_infer.plat2) & (match_type %in% c("strand_flip", "strand_flip_allele_swap"))) ~ "wildcard_infer_flip",
        .default = match_type
      )
    )

  # final clean up: columns and types
  valid_matches <- valid_matches %>%
    # remove intermediate columns for matching/flip
    select(!matches(r"(^matching\.plat[1-2]\.a[1-2](\.flip)?$)")) %>%
    # remove temporary columns for wildcard inference
    select(!matches(r"(^((TEMP_wildcard)|(no_alleles)|(missing_gt)|(valid_infer))\.plat[1-2]$)")) %>%
    # convert match_status, match_type to factor
    mutate(
      match_status = factor(match_status, levels = c("SUCCESS", "FAIL")),
      # decreasing levels of confidence
      match_type = factor(match_type, levels = c(
        "exact_match", "allele_swap", "strand_flip", "strand_flip_allele_swap",
        "wildcard_infer", "wildcard_infer_flip", "wildcard_any", "exact_match_GT0",
        "position_not_found", "alleles_mismatched", "alleles_mismatched_GT0", "alleles_unspecified", "non_SNP_non_exact"
      ))
    )

  return(valid_matches)
}

dedup_and_summarise_matches <- function(variant_counts, match_res, output_filepaths, match_cols = c("match_ID", "match_NUM")) {
  cat("", file = output_filepaths$summary) # clear file contents
  # add variant counts for each platform
  for (platform in names(variant_counts)) {
    cat("#", platform, "variants:", variant_counts[[platform]], "\n", file = output_filepaths$summary, append = TRUE)
  }
  cat("# Matches:", nrow(match_res), "\n", file = output_filepaths$summary, append = TRUE)

  # set ID/A1/A2 for plat2 to NA if match_status = FAIL
  match_res_dedup <- match_res %>% mutate(across(
    match_cols,
    ~ if_else(match_status == "FAIL", NA, .x)
  ))

  # remove variants where all genotype calls are missing (PLINK '0')
  # see https://www.cog-genomics.org/plink/1.9/input#missing_genotype
  match_res_dedup <- match_res_dedup %>%
    filter(!(A1 == "0" & A2 == "0"))
  cat("# Remove invalid", names(variant_counts)[1], "genotype calls (0,0):", nrow(match_res_dedup), "\n", file = output_filepaths$summary, append = TRUE)

  # prioritise clearest successful match + shortest wildcard alleles
  # deduplicate geno variants (CHROM, POS, A1, A2) even if ID unique
  match_res_dedup <- match_res_dedup %>%
    arrange(match_status, match_type, nchar(match_ID)) %>%
    slice_head(by = c(CHROM, POS, A1, A2), n = 1)
  cat("# Remove duplicate", names(variant_counts)[1], "variants:", nrow(match_res_dedup), "\n", file = output_filepaths$summary, append = TRUE)

  # deduplicate lcwgs variants (match_ID), retain all NA values (match_status = FAIL)
  match_res_dedup <- rbind(
    match_res_dedup %>% filter(!is.na(match_ID)) %>% slice_head(by = match_ID, n = 1),
    match_res_dedup %>% filter(is.na(match_ID))
  ) %>% arrange(NUM)
  cat("# Remove duplicate", names(variant_counts)[2], "variant matches:", nrow(match_res_dedup), "\n", file = output_filepaths$summary, append = TRUE)

  # print final counts
  cat("# FINAL MATCHES:", nrow(match_res_dedup), "\n", file = output_filepaths$summary, append = TRUE)

  # final matching outcomes
  table(match_res_dedup$match_status, useNA = 'ifany') # overall match rate
  cat("# Match FAIL:", sum(match_res_dedup$match_status == "FAIL"), "\n", file = output_filepaths$summary, append = TRUE)
  cat("# Match SUCCESS:", sum(match_res_dedup$match_status == "SUCCESS"), "\n", file = output_filepaths$summary, append = TRUE)

  # unique positions among overlapping variants
  num_chrpos <- match_res_dedup %>% filter(match_status == "SUCCESS") %>% select(CHROM, POS) %>% n_distinct()
  cat("# Unique CHROM, POS:", num_chrpos, "\n", file = output_filepaths$summary, append = TRUE)

  # save raw variant matches (with duplicates/FAIL), for debug
  match_res %>% arrange(NUM) %>% write.csv(output_filepaths$raw, quote = FALSE, row.names = FALSE)

  # save variant matching key (SUCCESS only)
  match_res_dedup %>% filter(match_status == "SUCCESS") %>% arrange(NUM) %>% write.csv(output_filepaths$key, quote = FALSE, row.names = FALSE)

  # save match status/types summary
  match_summary <- match_res_dedup %>% select(match_status, match_type) %>%
    table(useNA = 'ifany') %>% as.data.frame() %>% filter(Freq != 0) %>%
    mutate(Prop = round(Freq / sum(Freq) * 100, digits = 3)) %>%
    arrange(match_status, desc(Freq), match_type)
  write.table(match_summary, output_filepaths$summary, append = TRUE, sep= ",", quote = FALSE, row.names = FALSE)

  return(match_res_dedup)
}

match_positions_wgs <- function(geno_arr) {
  # read variants
  geno_variants <- get_variants(geno_arr)
  wgs_variants <- get_variants(paste0("lc_wgs-", geno_arr))

  # define output filepaths
  output_filepaths <- get_output_filepaths(geno_arr, "lcwgs")

  # initial merge: inner join by CHROM and POS
  matched_variants <- merge(
    prep_variants_for_merge(geno_variants),
    prep_variants_for_merge(wgs_variants, prefix = "match_", valid_ID = FALSE),
    by = c("CHROM", "POS"),
    all.x = TRUE,
    suffixes = c(".geno", ".wgs")
  ) %>%
    relocate(NUM, ID, .before = 1) %>%
    select(!match_NUM) # NUM not meaningful for lcwgs subsets

  # intermediate columns for variant allele matching: wildcard match
  # PLINK A1 = 0 if all samples have same genotype (A2 homogeneous)
  # infer missing allele from IDs in chrom_pos_a1_a2 / chrom:pos:ref:alt format
  matched_variants$wildcard.geno <- infer_wildcard(
    matched_variants,
    allele_cols = c("A1.geno", "A2.geno"),
    infer_col = "ID"
  )

  # matching results: match_status, match_type
  match_res <- matched_variants %>%
    validate_matches(
      platform_suffixes = c(".geno", ".wgs"),
      wildcard_cols = c("wildcard.geno", NA)
    ) %>%
    rename(A1 = "A1.geno", A2 = "A2.geno") %>%
    select(!matches(r"((^A[1-2]\.wgs$)|(wildcard))")) %>%
    arrange(NUM)

  # deduplicate and save matching results + save matching summary
  variant_counts <- list(nrow(geno_variants), nrow(wgs_variants))
  names(variant_counts) <- c(geno_arr, "lc-WGS")
  match_res_dedup <- dedup_and_summarise_matches(
    variant_counts, match_res, output_filepaths,
    match_cols = c("match_ID")
  )

  cat(
    nrow(geno_variants), geno_arr, "X", nrow(wgs_variants), "lc-WGS =",
    nrow(matched_variants), "inner join =", nrow(match_res), "matches =", nrow(match_res_dedup), "final res\n"
  )
}

match_positions_geno <- function(platform1, platform2) {
  # read variants
  plat1_variants <- get_variants(platform1)
  plat2_variants <- get_variants(platform2)

  # define output filepaths
  output_filepaths <- get_output_filepaths(platform1, platform2)

  # initial merge: inner join by CHROM and POS
  matched_variants <- merge(
    prep_variants_for_merge(plat1_variants),
    prep_variants_for_merge(plat2_variants, prefix = "match_"),
    by = c("CHROM", "POS"),
    all.x = TRUE,
    suffixes = c(".plat1", ".plat2")
  ) %>%
    relocate(NUM, ID, .before = 1)

  # intermediate columns for variant allele matching: wildcard match
  # PLINK A1 = 0 if all samples have same genotype (A2 homogeneous)
  # infer missing allele from IDs in chrom_pos_a1_a2 / chrom:pos:ref:alt format
  for (pnum in 1:2) {
    wildcard_col <- paste0("wildcard.plat", pnum)
    matched_variants[[wildcard_col]] <- infer_wildcard(
      matched_variants,
      allele_cols = paste0(c("A1", "A2"), ".plat", pnum),
      infer_col = c("ID", "match_ID")[pnum]
    )
  }

  # matching results: match_status, match_type
  match_res <- matched_variants %>%
    validate_matches() %>%
    # keep only A1/A2 from platform1
    rename(A1 = "A1.plat1", A2 = "A2.plat1") %>%
    select(!matches(r"(^A[1-2]\.plat2$)")) %>%
    # remove wildcard columns
    select(!matches("wildcard")) %>%
    # arrange in platform1 variant sequence
    arrange(NUM)

  # deduplicate and save matching results + save matching summary
  variant_counts <- list(nrow(plat1_variants), nrow(plat2_variants))
  names(variant_counts) <- c(platform1, platform2)
  match_res_dedup <- dedup_and_summarise_matches(
    variant_counts, match_res, output_filepaths,
    match_cols = c("match_ID", "match_NUM")
  )

  cat(
    nrow(plat1_variants), platform1, "X", nrow(plat2_variants), platform2, "=",
    nrow(matched_variants), "inner join =", nrow(match_res), "matches =", nrow(match_res_dedup), "final res\n"
  )
}

# genotyping arrays vs lc-WGS
for (geno_arr in arr_prefix) {
  cat("[", geno_arr, "-", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "]\n")
  match_positions_wgs(geno_arr)
}

# genotyping arrays, pairwise: platform1 = smaller array
for (pair in combn(names(sort(arr_size)), 2, simplify = FALSE)) {
  cat("[", pair, "-", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "]\n")
  match_positions_geno(pair[1], pair[2])
}
