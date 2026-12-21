#!/usr/bin/env Rscript

library(argparse)
library(ampseqQC)

parser <- ArgumentParser(description = "Render the ampseqQC HTML report and split filtered tables")
parser$add_argument("--results-dir", required = TRUE, help = "Mad4hatter results directory")
parser$add_argument("--manifest", required = TRUE, help = "Sample manifest")
parser$add_argument("--qc-dir", required = TRUE, help = "Directory for the HTML report and QC summary tables")
parser$add_argument("--filtered-dir", required = TRUE, help = "Directory for filtered allele and resistance-marker tables")
parser$add_argument("--amplicon-info", required = TRUE, help = "Panel amplicon information table")
parser$add_argument("--standardise-sample-name", default = "true", help = "Trim Illumina suffixes from sample names [default: true]")
parser$add_argument("--read-threshold", type = "double", default = 100, help = "Reads needed to count a target as amplified [default: 100]")
parser$add_argument("--read-filter", type = "double", default = 0, help = "Minimum reads per allele [default: 0]")
parser$add_argument("--af-filter", type = "double", default = 0.01, help = "Minimum within-sample allele frequency [default: 0.01]")
parser$add_argument("--negative-control-read-threshold", type = "double", default = 50, help = "Reads above which a negative control target is reported [default: 50]")
parser$add_argument("--reprep-threshold", type = "double", default = 0.5, help = "Proportion of targets amplified below which a sample needs re-prep [default: 0.5]")
parser$add_argument("--repool-threshold", type = "double", default = 0.75, help = "Proportion of targets amplified below which a sample needs re-pool [default: 0.75]")
parser$add_argument("--allele-col", default = "pseudocigar_masked", help = "Allele ID column [default: pseudocigar_masked]")
parser$add_argument("--long-target-threshold", type = "double", default = 275, help = "Targets longer than this are excluded from QC [default: 275]")
parser$add_argument("--filter-wsaf-final-allele-table", default = "true", help = "Apply af_filter to filtered allele tables [default: true]")
args <- parser$parse_args()

as_flag <- function(value) {
  tolower(as.character(value)) %in% c("true", "t", "1", "yes")
}

panel_from_amplicon_info <- function(amplicon_info_path) {
  panel_information <- utils::read.delim(amplicon_info_path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!"pool" %in% names(panel_information)) {
    stop("Panel information has no `pool` column: ", amplicon_info_path, call. = FALSE)
  }

  pools <- unique(trimws(unlist(strsplit(as.character(panel_information$pool), ",", fixed = TRUE))))
  pools <- pools[!is.na(pools) & pools != ""]
  defaults <- default_panel_settings()
  unknown_pools <- setdiff(pools, names(defaults$pool_reactions))

  if (length(unknown_pools) == 0) {
    return(defaults)
  }

  # Unmapped pools are each treated as their own reaction.
  extra_reactions <- stats::setNames(unknown_pools, unknown_pools)
  panel_settings(extra_reactions, base = defaults)
}

dir.create(args$qc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(args$filtered_dir, recursive = TRUE, showWarnings = FALSE)

qc_dir <- normalizePath(args$qc_dir, mustWork = TRUE)
filtered_dir <- normalizePath(args$filtered_dir, mustWork = TRUE)
manifest_file <- normalizePath(args$manifest, mustWork = TRUE)

panel <- panel_from_amplicon_info(args$amplicon_info)

render_qc_report(
  results_dir = args$results_dir,
  manifest_file = manifest_file,
  output_dir = qc_dir,
  panel = panel,
  standardise_sample_name = as_flag(args$standardise_sample_name),
  read_threshold = args$read_threshold,
  read_filter = args$read_filter,
  af_filter = args$af_filter,
  negative_control_read_threshold = args$negative_control_read_threshold,
  reprep_threshold = args$reprep_threshold,
  repool_threshold = args$repool_threshold,
  allele_col = args$allele_col,
  long_target_threshold = args$long_target_threshold,
  filter_wsaf_final_allele_table = as_flag(args$filter_wsaf_final_allele_table)
)

filtered_files <- c(
  "allele_data_filtered.txt",
  "allele_data_collapsed_filtered.txt",
  "resmarker_table_filtered.txt",
  "resmarker_microhaplotype_table_filtered.txt"
)

for (filtered_file in filtered_files) {
  source_path <- file.path(qc_dir, filtered_file)
  if (file.exists(source_path)) {
    file.rename(source_path, file.path(filtered_dir, filtered_file))
  }
}

# Keep the original manifest, including any extra columns, with the QC outputs.
invisible(file.copy(manifest_file, file.path(qc_dir, basename(manifest_file)), overwrite = TRUE))
