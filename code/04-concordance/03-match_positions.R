library(dplyr)
library(tidyr)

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
    variants <- read.table(gzfile(vcf_filepath), header = FALSE, comment.char = "#")[,1:5]
    colnames(variants) <- c("CHROM", "POS", "ID", "A1", "A2")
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

flip_alleles <- function(allele_str) {
  if (is.na(allele_str)) {
    return(NA)
  } else {
    flip_str <- sapply(
      strsplit(allele_str, "")[[1]], function(allele)
        list(
          "A" = "T",
          "T" = "A",
          "C" = "G",
          "G" = "C"
        )[[allele]]
    )
    return(paste(flip_str, collapse = ""))
  }
}

match_positions <- function(geno_arr) {
  # read variants
  geno_variants <- get_variants(geno_arr)
  wgs_variants <- get_variants(paste0("lc_wgs-", geno_arr))

  # define output filepaths
  output_file <- sapply(c("raw", "key", "summary"), function(suffix)
      paste0("data/variant_matching/", geno_arr, "-", "lcwgs_", suffix, ".csv"),
    simplify = FALSE
  )

  # initial merge: inner join by CHROM and POS
  matched_variants <- merge(
    geno_variants %>% mutate(NUM = row_number()),
    wgs_variants %>% select(!ID),
    by = c("CHROM", "POS"),
    all.x = TRUE,
    suffixes = c(".geno", ".wgs")
  )

  # intermediate columns for variant allele matching
  matched_variants <- matched_variants %>%
    separate_wider_regex(
      ID, c(
        "(?:[Cc]hr)?[0-9XYM]+.*[-_:][0-9]+[-_:]",
        ID.A1 = "[ATCG]+", "[-_:]?", ID.A2 = "[ATCG]+"
      ),
      too_few = "align_start", cols_remove = FALSE
    ) %>%
    mutate(
      # intermediate columns: strand flip
      A1.wgs.flip = sapply(A1.wgs, flip_alleles),
      A2.wgs.flip = sapply(A2.wgs, flip_alleles),
      ID.A1.flip = sapply(ID.A1, flip_alleles),
      ID.A2.flip = sapply(ID.A2, flip_alleles),
      # intermediate columns: wildcard match
      # PLINK A1 = 0 if all samples have same genotype (A2 homogeneous)
      # infer missing allele from IDs in chrom_pos_a1_a2 / chrom:pos:ref:alt format
      A1.geno.wildcard = case_when(
        (A1.geno != "0") ~ NA, # not a wildcard
        is.na(ID.A1) | is.na(ID.A2) ~ NA, # ID not in expected format
        (A1.geno == "0" & A2.geno == "0") ~ NA, # both alleles missing genotype calls
        (A2.geno == ID.A1) ~ ID.A2, # known allele matches ID.A1, wildcard = ID.A2
        (A2.geno == ID.A2) ~ ID.A1, # known allele matches ID.A2, wildcard = ID.A1
        (A2.geno == ID.A1.flip) ~ ID.A2.flip, # known allele matches ID.A1 flipped
        (A2.geno == ID.A2.flip) ~ ID.A1.flip, # known allele matches ID.A2 flipped
        .default = NA, # known allele (A2.geno) matches neither part of ID
      ),
      A1.geno.wildcard.flip = sapply(A1.geno.wildcard, flip_alleles)
    ) %>%
    select(!matches(r"(^ID.A[1-2](.flip)?$)"))

  # matching results: match_status, match_type
  match_res <- matched_variants %>%
    relocate(NUM, ID, .before = 1) %>%
    mutate(
      case = case_when(
        # no lc-WGS variant at same position
        is.na(A1.wgs) | is.na(A2.wgs) ~ "FAIL-position_not_found",
        # both alleles are missing genotype calls (PLINK '0')
        (A1.geno == "0") & (A2.geno == "0" ) ~ "FAIL-alleles_unspecified",
        # compare both alleles
        (A1.geno == A1.wgs) & (A2.geno == A2.wgs) ~ "SUCCESS-exact_match",
        (A1.geno == A2.wgs) & (A2.geno == A1.wgs) ~ "SUCCESS-allele_swap",
        # compare alleles and allow for any wildcard (missing genotype calls)
        (A1.geno == "0") & is.na(A1.geno.wildcard) &
          (A2.geno == A2.wgs | A2.geno == A1.wgs) ~ "SUCCESS-wildcard_any",
        # compare alleles to inferred wildcard from ID (missing genotype calls)
        (A1.geno == "0") & (
            (A1.geno.wildcard == A1.wgs & A2.geno == A2.wgs) |
            (A1.geno.wildcard == A2.wgs & A2.geno == A1.wgs)
          ) ~ "SUCCESS-wildcard_infer",
        (A1.geno == "0") & (
            (A1.geno.wildcard.flip == A1.wgs & sapply(A2.geno, flip_alleles) == A2.wgs) |
            (A1.geno.wildcard.flip == A2.wgs & sapply(A2.geno, flip_alleles) == A1.wgs)
          ) ~ "SUCCESS-wildcard_infer_flip",
        # skip strand flip for non-SNPs
        (nchar(A1.geno) > 1) | (nchar(A2.geno) > 1) ~ "FAIL-non_SNP",
        # compare alleles and allow for strand flip
        (A1.geno == A1.wgs.flip) & (A2.geno == A2.wgs.flip) ~ "SUCCESS-strand_flip",
        (A1.geno == A2.wgs.flip) & (A2.geno == A1.wgs.flip) ~ "SUCCESS-strand_flip_allele_swap",
        # alleles mismatched for variants at same position
        .default = "FAIL-alleles_mismatched"
      )
    ) %>%
    separate_wider_delim(case, delim = "-", names = c("match_status", "match_type")) %>%
    mutate(
      match_status = factor(match_status, levels = c("SUCCESS", "FAIL")),
      match_type = factor(match_type, levels = c(
        "exact_match", "allele_swap", "strand_flip", "strand_flip_allele_swap",
        "wildcard_infer", "wildcard_infer_flip", "wildcard_any",
        "position_not_found", "alleles_unspecified", "alleles_mismatched", "non_SNP"
      )),
    ) %>%
    mutate(
      across(matches("^A[1-2]\\.wgs"),
        ~ if_else(match_status == "FAIL", NA, .x)
      ),
      match_ID = if_else(
        match_status == "FAIL", NA,
        paste(CHROM, POS, A1.wgs, A2.wgs, sep = ":")
      )
    ) %>%
    rename(A1 = "A1.geno", A2 = "A2.geno") %>%
    select(!matches(r"((^A[1-2].wgs(.flip)?$)|(wildcard))")) %>%
    arrange(NUM)

  cat("#", geno_arr, "variants:", nrow(geno_variants), "\n", file = output_file$summary, append = FALSE)
  cat("#", "lc-WGS", "variants:", nrow(wgs_variants), "\n", file = output_file$summary, append = TRUE)
  cat("# Matches:", nrow(match_res), "\n", file = output_file$summary, append = TRUE)

  # remove variants where all genotype calls are missing (PLINK '0')
  # see https://www.cog-genomics.org/plink/1.9/input#missing_genotype
  match_res_dedup <- match_res %>%
    filter(!(A1 == "0" & A2 == "0"))
  cat("# Remove invalid", geno_arr, "genotype calls (0,0):", nrow(match_res_dedup), "\n", file = output_file$summary, append = TRUE)

  # prioritise clearest successful match + shortest wildcard alleles
  # deduplicate geno variants (CHROM, POS, A1, A2)
  match_res_dedup <- match_res_dedup %>%
    arrange(match_status, match_type, nchar(match_ID)) %>%
    slice_head(by = c(CHROM, POS, A1, A2), n = 1)
  cat("# Remove duplicate", geno_arr, "variants:", nrow(match_res_dedup), "\n", file = output_file$summary, append = TRUE)

  # deduplicate lcwgs variants (match_ID)
  match_res_dedup <- match_res_dedup %>%
    slice_head(by = match_ID, n = 1)
  cat("# Remove duplicate lc-WGS variant matches:", nrow(match_res_dedup), "\n", file = output_file$summary, append = TRUE)

  # print final counts
  cat("# FINAL MATCHES:", nrow(match_res_dedup), "\n", file = output_file$summary, append = TRUE)
  cat(nrow(geno_variants), geno_arr, "X", nrow(wgs_variants), "lc-WGS = ", nrow(matched_variants), "inner join =", nrow(match_res), "matches =", nrow(match_res_dedup), "final res\n")
  table(match_res_dedup$match_status, useNA = 'ifany') # overall match rate

  # save raw variant matches (with duplicates), for debug
  match_res %>% arrange(NUM) %>% write.csv(output_file$raw, quote = FALSE, row.names = FALSE)

  # save variant matching key
  match_res_dedup %>% arrange(NUM) %>% write.csv(output_file$key, quote = FALSE, row.names = FALSE)

  # save match status/types summary
  match_summary <- match_res_dedup %>% select(match_status, match_type) %>%
    table(useNA = 'ifany') %>% as.data.frame() %>% filter(Freq != 0) %>%
    mutate(Prop = round(Freq / sum(Freq) * 100, digits = 3)) %>%
    arrange(match_status, desc(Freq), match_type)
  write.table(match_summary, output_file$summary, append = TRUE, sep= ",", quote = FALSE, row.names = FALSE)
}

match_positions("Axiom")
match_positions("GDA")
match_positions("GSA")
match_positions("OncoArray")
