log <- file(snakemake@log[[1]], open="wt")
sink(log)
sink(log, type="message")
rlang::global_entrace()
library(tidyverse)

samples <- read_tsv(snakemake@input[["sample_sheet"]])

coverage_files <- snakemake@input[["cov"]] |>
  enframe(value = "Sample_ID") |>
  mutate(
    Sample_ID = str_split_i(Sample_ID, "/", i = -1),
    sample_name = str_remove(
      Sample_ID,
      fixed(".bismark.cov.gz")
    )
  )
rnbeads_samples <- samples |>
  left_join(coverage_files, by = "sample_name") |>
  select(Sample_ID, everything())

write_csv(rnbeads_samples, file = snakemake@output[["sample_annotation"]])

