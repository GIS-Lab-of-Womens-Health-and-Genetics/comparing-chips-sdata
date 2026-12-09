library(dplyr)

read_vcf <- function(vcf_filepath) {
  vcf_lines <- readLines(gzfile(vcf_filepath))
  vcf_lines <- sub("^#", "", vcf_lines) # comments: '##...' -> '#...', header: '#CHROM' -> 'CHROM...'
  vcf_df <- read.table(text = vcf_lines, header = TRUE, comment.char = "#", na.strings = c(".", "./.")) %>%
    rename(A1 = REF, A2 = ALT) %>%
    select(ID, CHROM, POS, A1, A2, matches("^WHS[0-9]{3}$")) %>%
    mutate(across(everything(), trimws)) # remove whitespace
  return(vcf_df)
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
