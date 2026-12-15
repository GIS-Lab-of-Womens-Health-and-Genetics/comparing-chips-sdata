library(R.utils)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(cowplot)

source("code/04-concordance/concordance_helpers.R")

# define constants
arr_prefix <- c("Axiom", "GDA", "GSA", "OncoArray")
arr_size <- sapply(arr_prefix, function(arr)
  countLines(paste0("data/genotyping_arrays/", arr, "_genotyped.bim"))
)

get_filename_stem <- function(platform1, platform2 = "lc-WGS") {
  return(paste0(platform1, "-", ifelse(platform2 == "lc-WGS", "lcwgs", platform2)))
}

get_genotype_calls <- function(platform) {
  is_wgs_subset <- grepl("^lcwgs", platform) # lcwgs-*
  # get VCF filepath
  if (is_wgs_subset) {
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
  # additional processing for lc-WGS subsets
  if (is_wgs_subset) {
    vcf_df <- vcf_df %>% mutate(
      ID = paste(CHROM, POS, A1, A2, sep = ":"), # set ID
      across(matches("^WHS[0-9]{3}$"), function(sample) sub("(:[^:]+){3}", "", sample)) # FORMAT = GT:AD:DP:GQ
    )
  }
  # select columns
  vcf_df <- vcf_df %>%
    select(ID, A1, A2, matches("^WHS[0-9]{3}$"))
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

merge_genotype_calls <- function(match_key, plat1_calls, plat2_calls, platform_names = NULL, sample_ID_list = NULL) {
  # assume platform2 larger and more complete
  # apply transformations to platform2 + convert to alleles + merge with match key
  plat2_merged <- merge(
    match_key,
    plat2_calls,
    by = "match_ID", all.x = TRUE,
    suffixes = c("", ".matched")
  ) %>%
    mutate(
      # flip strand if needed, before converting to alleles
      across(
        matches(r"(^A[1-2]\.matched$)"),
        function(x) if_else(
          grepl("strand_flip", match_type),
          sapply(x, flip_alleles),
          x
        )
      ),
      TEMP_is_SNP = (nchar(A1) == 1) & (nchar(A2) == 1)
    ) %>%
    convert_to_alleles(allele_cols = c("A1.matched", "A2.matched")) %>%
    select(!matches(r"(^A[1-2]\.matched$)"))

  # convert PLINK genotype calls to alleles
  plat1_calls <- plat1_calls %>%
    convert_to_alleles(allele_cols = c("A1", "A2")) %>%
    mutate(TEMP_is_SNP = (nchar(A1) == 1) & (nchar(A2) == 1)) %>%
    select(!matches("^A[1-2]$"))

  # subset to specified sample_IDs
  if (!is.null(sample_ID_list)) {
    plat2_merged <- plat2_merged %>% select(!matches("^WHS[0-9]{3}$"), all_of(sample_ID_list))
    plat1_calls <- plat1_calls %>% select(!matches("^WHS[0-9]{3}$"), all_of(sample_ID_list))
  }

  # merge genotyping array calls
  res_merged <- merge(
    plat2_merged, plat1_calls,
    by = "ID",
    all.x = TRUE,
    suffixes = paste0(".platform", 1:2)
  ) %>%
  mutate(is_SNP = (TEMP_is_SNP.platform1 & TEMP_is_SNP.platform2)) %>%
  select(!matches("^TEMP_is_SNP\\.platform[1-2]$"))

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

  # rename platforms if specified
  if (!is.null(platform_names) & (length(platform_names) == 2)) {
    tmp_rename_vec <- paste0("platform", 1:2)
    names(tmp_rename_vec) <- platform_names
    res_merged <- res_merged %>% rename(all_of(tmp_rename_vec))
  }

  return(res_merged)
}

get_summary_stats <- function(df, col, thresholds = NULL) {
  values <- df[[col]]
  sum_stats <- data.frame(
    min = min(values, na.rm = TRUE),
    Q1 = quantile(values, 0.25, na.rm = TRUE),
    median = median(values, na.rm = TRUE),
    Q3 = quantile(values, 0.75, na.rm = TRUE),
    max = max(values, na.rm = TRUE),
    mean = mean(values, na.rm = TRUE),
    SD = sd(values, na.rm = TRUE)
  )
  if (!is.null(thresholds)) 
    for (t in thresholds) {
      # N_t = number of entries were col value >= t
      threshold_col <- paste0("N_", t)
      sum_stats[[threshold_col]] <- sum(values >= t)
    }
  return(sum_stats)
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

save_concordance_summary <- function(concordance_df, platform_names, summary_filepath, add_sum_stats = NULL) {
  # variant matching summary
  matching_summary <- readLines(paste0("data/variant_matching/", get_filename_stem(platform_names[1], platform_names[2]), "_summary.csv"))
  matching_summary <- matching_summary[grepl("^#", matching_summary)] # only comment lines
  matching_summary <- sub("^# ", "", matching_summary) # remove comment character
  # convert to dataframe
  matching_summary <- bind_rows(lapply(matching_summary, function(x) {
    l <- strsplit(x, ": ")[[1]]
    return(list("desc" = l[1], "value" = as.numeric(l[2])))
  })) %>%
    mutate(
      # change value to number removed (<0), instead of number after removing
      value = case_when(
        grepl("^Remove", desc) ~ value - lag(value),
        desc == "Match FAIL" ~ (-1) * value,
        .default = value
      ),
      # rename desc of final match status counts for clarity
      desc = case_when(
        (desc == "Matches") ~ "Initial matches by CHROM, POS",
        (desc == "FINAL MATCHES") ~ "Deduplicated variant match entries",
        (desc == "Match FAIL") ~ "Remove variants without successful match",
        (desc == "Match SUCCESS") ~ "Total overlapping variants (final successful matches)",
        (desc == "Unique CHROM, POS") ~ "Total unique CHROM, POS among overlapping variants",
        .default = desc
      )
    )

  # concordance summary
  conc_counts <- table(concordance_df$concordant, useNA = 'always') %>% as.list()
  conc_valid <- sum(!is.na(concordance_df$concordant))
  conc_summary <- bind_rows(list(
    list(desc = "Number of samples checked", value = length(sample_IDs$participant)),
    list(desc = "Number of comparisons (variants X samples) checked", value = nrow(concordance_df)),
    list(desc = "Remove invalid comparisons", value = conc_counts$`NA` * (-1)),
    list(desc = "Total valid comparisons", value = conc_valid),
    list(desc = "Total concordant", value =  conc_counts$`TRUE`),
    list(desc = "Total discordant", value = conc_counts$`FALSE`),
    list(desc = "Total concordance rate (%)", value = conc_counts$`TRUE` / conc_valid * 100)
  ))

  output <- rbind(matching_summary, conc_summary)
  if (!is.null(add_sum_stats)) {
    for (desc_prefix in names(add_sum_stats)) {
      sum_stats <- add_sum_stats[[desc_prefix]]
      sum_stats <- sum_stats %>%
        pivot_longer(everything(), names_to = "desc", values_to = "value") %>%
        mutate(desc = paste0(desc_prefix, ", ", desc))
      output <- rbind(output, sum_stats)
    }
  }
  write_csv(output, summary_filepath, col_names = FALSE)

  return(pull(output, var = value, name = desc))
}

histogram_variant_concordance <- function(var_concordance, num_overlap_var, total_var_list) {
  # histogram: distribution of variant-level concordance
  pct_stats <- get_summary_stats(var_concordance, "pct")
  cat(prettyNum(num_overlap_var, big.mark = ","), "overlapping variants", end = " ")
  for (plat in names(total_var_list)) {
    num_total_var <- total_var_list[plat]
    if (is.na(num_total_var) | num_total_var == 0) next
    cat("(", round(num_overlap_var/num_total_var*100, 1), "% ", plat, " variants)", sep = "", end = " ")
  }
  cat("\n")

  pct_stats$label <- with(pct_stats, paste0(
    "Median: ", format(median, digits=3, nsmall=2, big.mark=",", scientific=FALSE),
    "% (IQR: ", format(Q1, digits=3, nsmall=2, big.mark=",", scientific=FALSE), "% - ",
    format(Q3, digits=3, nsmall=2, big.mark=",", scientific=FALSE), "%)",
    "\n",
    "Mean: ", format(mean, digits=3, nsmall=2, big.mark=",", scientific=FALSE),
    "% (SD: ", format(SD, digits=3, nsmall=2, big.mark=",", scientific=FALSE), "%)"
  ))
  plot <- ggplot(var_concordance, aes(x = pct, y = after_stat(count) / nrow(var_concordance))) +
    geom_histogram(fill = "darkslategrey", breaks = seq(0, 100, 5)) +
    geom_label(
      data = pct_stats, mapping = aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
      vjust = "top", hjust = "left",
      border.colour = "darkgrey", alpha = 0.6, label.r = unit(0, "lines"),
      label.padding = unit(0.4, "lines"), size = 3.75
    ) +
    scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 10), expand = c(0, 2)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1), expand = c(0, 0.02)) +
    labs(x = "Genotype concordance (%)", y = "Proportion of variants", title = paste(names(total_var_list), collapse = " & "), subtitle = paste(prettyNum(num_overlap_var, big.mark = ","), "unique overlapping variants")) +
    theme_bw() + theme(plot.subtitle = element_text(size = 10), panel.background = element_rect(colour = "darkgrey"))

  return(plot)
}

histogram_sample_concordance <- function(sample_concordance, plot_title = "") {
  # histogram: distribution of sample-level concordance
  plot <- ggplot(sample_concordance, aes(x = pct)) +
    geom_histogram(fill = "lightgrey", colour = "darkslategrey", breaks = seq(0, 100, 5)) +
    scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 10), expand = c(0, 2)) +
    scale_y_continuous(limits = c(0, 90), breaks = seq(0, 100, 5), minor_breaks = seq(0, 100), expand = c(0, 2)) +
    labs(x = "Genotype concordance (%)", y = "Samples", title = plot_title) +
    theme_bw()
  return(plot)
}

concordance_main <- function(platform1, platform2, sample_IDs) {
  filename_stem <- get_filename_stem(platform1, platform2)
  match_key <- read.csv(paste0("data/variant_matching/", filename_stem, "_key.csv"))

  # read genotype calls: PLINK (genotyping array) / VCF GT (lc-WGS)
  plat1_calls <- get_genotype_calls(platform1)
  print(plat1_calls[1:5,1:10])
  plat2_calls <- get_genotype_calls(ifelse(platform2 == "lc-WGS", paste0("lcwgs-", platform1), platform2)) %>%
    rename(match_ID = ID)
  print(plat2_calls[1:5,1:10])

  # only calculate genotype concordance for participants
  if (is.null(sample_IDs$participant)) {
    pt_ID <- intersect(colnames(plat1_calls), colnames(plat2_calls))
    pt_ID <- pt_ID[grepl("^WHS[0-9]{3}$", pt_ID) & !(pt_ID %in% unlist(sample_IDs))]
    sample_IDs$participant <- pt_ID
  }
  print(length(sample_IDs$participant))

  # merge genotype calls, determine concordance for each sample X variant (row)
  pt_merged <- merge_genotype_calls(
    match_key, plat1_calls, plat2_calls,
    sample_ID_list = sample_IDs$participant,
    platform_names = c(platform1, platform2)
  ) %>% mutate(
    concordant = (get(platform1) == get(platform2))
  )
  print(pt_merged[1:5,])
  write_csv(pt_merged, paste0("data/concordance/", filename_stem, "_ALL.csv.gz"))

  # variant-level concordance
  var_concordance <- aggregate_concordance(
    pt_merged,
    group_cols = pt_merged %>% select(NUM:match_type) %>% colnames()
  ) %>%
    arrange(NUM)
  print(summary(var_concordance))
  write_csv(var_concordance, paste0("data/concordance/", filename_stem, "_variants.csv.gz"))

  # sample-level concordance
  pt_concordance <- aggregate_concordance(pt_merged, group_cols = "sample_ID") %>%
    arrange(pct)
  print(summary(pt_concordance))
  write_csv(pt_concordance, paste0("data/concordance/", filename_stem, "_participants.csv.gz"))
  print(head(pt_concordance)) # sanity check for unexpected drastic differences

  return(list(
    pairname = filename_stem,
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

# save plots for panel figure later
var_hist_list <- list()
pt_hist_list <- list()
pt_bar_list <- list()

for (pair in c(
  lapply(names(arr_size), function(x) c(x, "lc-WGS")),
  combn(names(sort(arr_size)), 2, simplify = FALSE)
)) {
  cat("[", pair, "-", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "]\n")
  # calculate genotype concordance (%)
  res <- concordance_main(pair[1], pair[2], sample_IDs)

  sample_IDs <- res$sample_IDs

  # save final concordance summary
  res_summary <- save_concordance_summary(
    concordance_df = res$concordance,
    platform_names = pair,
    summary_filepath = paste0("data/concordance/", res$pairname, "_summary.csv"),
    add_sum_stats = list(
      "Variant-level concordance (%)" = get_summary_stats(res$var_concordance, "pct", thresholds = c(100)),
      "Sample-level concordance (%)" = get_summary_stats(res$pt_concordance, "pct")
    )
  )

  # determine platform display sequence in plot titles
  PLATFORM_SEQ <- c(names(arr_size), "lc-WGS")
  if (which(pair[1] == PLATFORM_SEQ) < which(pair[2] == PLATFORM_SEQ)) title_plat_seq <- pair
  else title_plat_seq <- pair[c(2,1)]

  # plot histogram for distribution of concordance aggregated by variants
  var_hist <- histogram_variant_concordance(
    res$var_concordance,
    num_overlap_var = res_summary[["Total overlapping variants (final successful matches)"]],
    total_var_list = sapply(title_plat_seq, function(p) unname(arr_size[p]))
  )
  var_hist_list[[res$pairname]] <- var_hist

  # plot histogram for distribution of concordance aggregated by participant samples
  pt_hist <- histogram_sample_concordance(res$pt_concordance, plot_title = paste(title_plat_seq[1], "&", title_plat_seq[2]))
  pt_hist_list[[res$pairname]] <- pt_hist
}

# arrange and save histogram panels
PLOT_SEQ <- c(9,8,5,1,10,7,2,6,3,4)
plot_grid(plotlist = var_hist_list[PLOT_SEQ], byrow = TRUE, nrow = 2, labels = "AUTO", label_size = 12)
ggsave("data/concordance/panel_hist_variant_concordance.png", dpi = 300, units = "in", width = 20, height = 8)
plot_grid(plotlist = pt_hist_list[PLOT_SEQ], byrow = TRUE, nrow = 2, labels = "AUTO", label_size = 12)
ggsave("data/concordance/panel_hist_participant_concordance.png", dpi = 300, units = "in", width = 20, height = 8)
