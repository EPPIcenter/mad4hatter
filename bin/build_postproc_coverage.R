#!/usr/bin/env Rscript

library(argparse)
library(dplyr)
library(tidyr)

parser <- ArgumentParser(description = "Build postprocessing coverage tables from DADA2 clusters and allele data")
parser$add_argument("--alleledata", required = TRUE, help = "Allele table")
parser$add_argument("--clusters", required = TRUE, help = "DADA2 clusters")
parser$add_argument("--amplicon-info", required = TRUE, help = "Panel amplicon information table")
parser$add_argument("--sample-coverage-out", default = "sample_coverage.txt", help = "Output sample coverage file")
parser$add_argument("--amplicon-coverage-out", default = "amplicon_coverage.txt", help = "Output amplicon coverage file")
args <- parser$parse_args()

allele_data <- utils::read.delim(args$alleledata, stringsAsFactors = FALSE)
clusters <- utils::read.delim(args$clusters, stringsAsFactors = FALSE)
amplicon_info <- utils::read.delim(args$amplicon_info, stringsAsFactors = FALSE)

dada2_sample <- clusters %>%
  group_by(sampleID) %>%
  summarise(OutputDada2 = sum(reads), .groups = "drop")

postproc_sample <- allele_data %>%
  group_by(sample_name) %>%
  summarise(OutputPostprocessing = sum(reads), .groups = "drop")

sample_names <- sort(unique(c(dada2_sample$sampleID, postproc_sample$sample_name)))

sample_coverage <- tibble(sample_name = sample_names) %>%
  left_join(dada2_sample, by = c("sample_name" = "sampleID")) %>%
  left_join(postproc_sample, by = "sample_name") %>%
  mutate(
    OutputDada2 = ifelse(is.na(OutputDada2), 0, OutputDada2),
    OutputPostprocessing = ifelse(is.na(OutputPostprocessing), 0, OutputPostprocessing),
    # Demultiplex coverage is unavailable in a postprocessing-only run.
    Input = OutputDada2,
    `No Dimers` = OutputDada2,
    Amplicons = OutputDada2
  ) %>%
  pivot_longer(
    cols = c(Input, `No Dimers`, Amplicons, OutputDada2, OutputPostprocessing),
    names_to = "stage",
    values_to = "reads"
  ) %>%
  select(sample_name, stage, reads)

dada2_amplicon <- clusters %>%
  group_by(sampleID, locus) %>%
  summarise(OutputDada2 = sum(reads), .groups = "drop")

postproc_amplicon <- allele_data %>%
  group_by(sample_name, target_name) %>%
  summarise(OutputPostprocessing = sum(reads), .groups = "drop")

amplicon_coverage <- tidyr::crossing(
  sample_name = sample_names,
  target_name = unique(amplicon_info$target_name)
) %>%
  left_join(dada2_amplicon, by = c("sample_name" = "sampleID", "target_name" = "locus")) %>%
  left_join(postproc_amplicon, by = c("sample_name", "target_name")) %>%
  mutate(
    OutputDada2 = ifelse(is.na(OutputDada2), 0, OutputDada2),
    OutputPostprocessing = ifelse(is.na(OutputPostprocessing), 0, OutputPostprocessing),
    reads = OutputDada2
  ) %>%
  select(sample_name, target_name, reads, OutputDada2, OutputPostprocessing)

utils::write.table(sample_coverage, args$sample_coverage_out, quote = FALSE, sep = "\t", row.names = FALSE)
utils::write.table(amplicon_coverage, args$amplicon_coverage_out, quote = FALSE, sep = "\t", row.names = FALSE)
