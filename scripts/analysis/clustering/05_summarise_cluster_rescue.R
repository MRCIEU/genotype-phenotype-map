#!/usr/bin/env Rscript
# Summarise what the low-power rescue in cluster_studies_in_ld_block.R added to the clusters: new
# groups by size, satellites (and the change in connectedness) by how connected each cluster was before, and
# what the rescued credible sets are, against the existing clusters.
#
# Writes analysis/clustering/cluster_rescue_summary_{new_groups,satellites,composition}.tsv
#
# Usage:
#   Rscript 05_summarise_cluster_rescue.R --results_version current

cmd_args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", cmd_args[grep("--file=", cmd_args)])
if (length(script_path) == 1L && nzchar(script_path)) {
  setwd(dirname(normalizePath(script_path)))
}

source("../../../pipeline_steps/constants.R")
source("relative_success_helpers.R") # write_panel_table()

parser <- argparser::arg_parser("Summarise the low-power studies rescued by the clustering step")
parser <- argparser::add_argument(
  parser,
  "--results_version",
  help = "Version label under RESULTS_DIR, or absolute path to a results directory",
  type = "character",
  default = "current"
)
args <- argparser::parse_args(parser)

versioned_results_dir <- if (grepl("^/", args$results_version)) {
  args$results_version
} else {
  file.path(sub("/$", "", results_dir), args$results_version)
}
analysis_dir <- file.path(versioned_results_dir, "analysis", "clustering")

clusters <- data.table::fread(file.path(versioned_results_dir, "coloc_clustered_results.tsv.gz"))
if (!"rescue_type" %in% names(clusters)) {
  stop("No rescue_type in ", versioned_results_dir, ": its LD blocks were clustered without the rescue")
}

rds_files <- Sys.glob(glue::glue("{ld_block_data_dir}*/*/*/igraph_clustered_results.rds"))
message("Reading ", length(rds_files), " igraph_clustered_results.rds files")
rescue_log <- lapply(rds_files, function(rds_file) {
  block_log <- readRDS(rds_file)$rescue_log
  if (is.null(block_log)) {
    stop("No rescue_log in ", rds_file, ": it was clustered before the rescue was added, so cluster it again")
  }
  return(dplyr::mutate(block_log, ld_block = sub(paste0("^", ld_block_data_dir), "", dirname(rds_file))))
}) |>
  dplyr::bind_rows() |>
  dplyr::filter(ld_block %in% clusters$ld_block)

new_group_summary <- rescue_log |>
  dplyr::filter(rescue_type == "new_group") |>
  dplyr::group_by(
    size = cut(final_size, c(2, 3, 4, 5, 10, 25, Inf), labels = c("3", "4", "5", "6-10", "11-25", ">25"))
  ) |>
  dplyr::summarise(
    groups = dplyr::n(),
    credible_sets = sum(final_size),
    mean_connectedness = mean(final_connectedness)
  )
write_panel_table(new_group_summary, "cluster_rescue_summary_new_groups", analysis_dir)

connectedness_bins <- c("<0.3", "0.3-0.5", "0.5-0.7", "0.7-0.85", ">=0.85")
# A cluster without candidate satellites isn't in the log, and still has its baseline connectedness
existing_clusters <- clusters |>
  dplyr::filter(rescue_type != "new_group") |>
  dplyr::distinct(ld_block, component, h4_connectedness) |>
  dplyr::left_join(dplyr::filter(rescue_log, rescue_type == "satellite"), by = c("ld_block", "component")) |>
  dplyr::mutate(
    baseline_connectedness = dplyr::coalesce(baseline_connectedness, h4_connectedness),
    n_added = dplyr::coalesce(n_added, 0L),
    n_rejected = dplyr::coalesce(n_rejected, 0),
    change = final_connectedness - baseline_connectedness,
    baseline_bin = cut(
      baseline_connectedness, c(-Inf, 0.3, 0.5, 0.7, 0.85, Inf),
      labels = connectedness_bins, right = FALSE
    )
  )
satellite_summary <- dplyr::bind_rows(
  existing_clusters,
  dplyr::mutate(existing_clusters, baseline_bin = "all")
) |>
  dplyr::group_by(baseline_bin = factor(baseline_bin, levels = c(connectedness_bins, "all"))) |>
  dplyr::summarise(
    clusters = dplyr::n(),
    clusters_changed = sum(n_added > 0),
    percent_changed = 100 * mean(n_added > 0),
    credible_sets_added = sum(n_added),
    credible_sets_rejected = sum(n_rejected),
    mean_change = mean(change[n_added > 0]),
    q05_change = quantile(change[n_added > 0], 0.05),
    q25_change = quantile(change[n_added > 0], 0.25),
    median_change = median(change[n_added > 0]),
    q75_change = quantile(change[n_added > 0], 0.75),
    q95_change = quantile(change[n_added > 0], 0.95),
    percent_changed_lowered = 100 * mean(change[n_added > 0] < 0)
  )
write_panel_table(satellite_summary, "cluster_rescue_summary_satellites", analysis_dir)

study_extractions <- data.table::fread(
  file.path(versioned_results_dir, "study_extractions.tsv.gz"),
  select = c("unique_study_id", "study", "cis_trans")
)
studies_processed <- data.table::fread(
  file.path(versioned_results_dir, "studies_processed.tsv.gz"),
  select = c("study_name", "data_type")
)
composition <- clusters |>
  dplyr::left_join(study_extractions, by = "unique_study_id") |>
  dplyr::left_join(studies_processed, by = c("study" = "study_name")) |>
  dplyr::count(rescue_type, data_type, cis_trans, name = "credible_sets") |>
  dplyr::group_by(rescue_type) |>
  dplyr::mutate(percent_of_rescue_type = 100 * credible_sets / sum(credible_sets)) |>
  dplyr::ungroup()
write_panel_table(composition, "cluster_rescue_summary_composition", analysis_dir)
