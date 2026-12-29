#!/usr/bin/env Rscript
# Benchmark the cutoffs of the low-power rescue in cluster_studies_in_ld_block.R. Read-only on the LD blocks: it
# runs that script's rescue_low_power_studies() on each block's existing clusters, once per set of cutoffs, then
# compares connectedness, coverage of the traits, and drug target-indication (T-I) pair support between them.
#
# The one bar of the rescue (rescue_min_connectedness and rescue_satellite_min_coverage) is varied, then the second is
# lowered on its own, which only affects clusters below the first. The group size doesn't affect anything else, so
# groups of 2 are kept and sizes are compared from the same run.
#
# Needs the T-I tables written by 02 in TI_PAIRS_DATA_DIR. Writes to --out_dir:
#   rescue_benchmark_p_value_cut.tsv, rescue_benchmark_clusters.tsv, rescue_benchmark_by_connectedness.tsv,
#   rescue_benchmark_group_sizes.tsv, rescue_benchmark_coverage.tsv, rescue_benchmark_ti_pairs.tsv,
#   rescue_benchmark_ti_pairs_by_pleiotropy.tsv and rescue_benchmark_members.tsv.gz
#
# Usage:
#   Rscript 06_benchmark_rescue_cutoffs.R --out_dir /path/to/output --cores 48
#   Rscript 06_benchmark_rescue_cutoffs.R --out_dir /path/to/output --n_blocks 100 # a random sample of blocks

cmd_args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", cmd_args[grep("--file=", cmd_args)])
if (length(script_path) == 1L && nzchar(script_path)) {
  setwd(dirname(normalizePath(script_path)))
}

source("../../../pipeline_steps/constants.R")
source("relative_success_helpers.R") # rs_from_table(), cluster_tier_support()

parser <- argparser::arg_parser("Benchmark the cutoffs of the low-power clustering rescue")
parser <- argparser::add_argument(
  parser,
  "--results_version",
  help = "Version label under RESULTS_DIR, or absolute path to a results directory, for the study metadata",
  type = "character",
  default = "current"
)
parser <- argparser::add_argument(
  parser,
  "--out_dir",
  help = "Output directory",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--n_blocks",
  help = "Only use a random sample of this many LD blocks",
  type = "integer",
  default = NA
)
parser <- argparser::add_argument(
  parser,
  "--cores",
  help = "Number of LD blocks to read at once",
  type = "integer",
  default = 48
)
args <- argparser::parse_args(parser)
dir.create(args$out_dir, recursive = TRUE, showWarnings = FALSE)

versioned_results_dir <- if (grepl("^/", args$results_version)) {
  args$results_version
} else {
  file.path(sub("/$", "", results_dir), args$results_version)
}

# Only the function definitions of the clustering step: sourcing it would run it
cluster_step <- parse("../../../pipeline_steps/cluster_studies_in_ld_block.R")
for (expression in as.list(cluster_step)) {
  is_function <- is.call(expression) && length(expression) == 3 && is.call(expression[[3]]) &&
    identical(expression[[3]][[1]], as.name("function"))
  if (is_function) eval(expression)
}

chosen <- 0.85
rescue_min_group_size <- 2
cutoffs <- dplyr::bind_rows(
  data.frame(connectedness = c(0.7, 0.8, chosen, 0.9, 1), coverage = c(0.7, 0.8, chosen, 0.9, 1)),
  data.frame(connectedness = chosen, coverage = c(0.5, 0.6, 0.7))
) |>
  dplyr::mutate(cutoffs = paste(connectedness, coverage, sep = "/"), .before = 1)

# The same filters as cluster_studies_in_ld_block.R, then its rescue with each set of cutoffs
block_list <- vroom::vroom("../../../pipeline_steps/data/default_block_list.csv", show_col_types = FALSE)
benchmark_block <- function(ld_block) {
  data.table::setDTthreads(1)
  paths <- ld_block_file_paths(ld_block)
  igraph_results <- readRDS(paths$igraph_clustered)

  finemapped_studies <- data.table::fread(
    paths$finemapped_studies,
    select = c("study", "unique_study_id", "min_p", "ignore", "cis_trans"),
    data.table = FALSE
  )
  pairwise_columns <- strsplit(readLines(paths$coloc_pairwise, n = 1), "\t")[[1]]
  used_columns <- match(c("unique_study_a", "study_a", "unique_study_b", "study_b", "h4"), pairwise_columns)
  coloc_results <- data.table::fread(
    cmd = glue::glue("zcat {shQuote(paths$coloc_pairwise)} | cut -f {paste(used_columns, collapse = ',')}"),
    data.table = FALSE,
    showProgress = FALSE
  )

  cis_trans_a <- finemapped_studies$cis_trans[match(coloc_results$study_a, finemapped_studies$study)]
  cis_trans_b <- finemapped_studies$cis_trans[match(coloc_results$study_b, finemapped_studies$study)]
  blocked_pair <- is_study_blocked(block_list, coloc_results$study_a, cis_trans_a) |
    is_study_blocked(block_list, coloc_results$study_b, cis_trans_b)
  coloc_results <- dplyr::filter(coloc_results, !blocked_pair)
  finemapped_studies <- finemapped_studies[
    !is_study_blocked(block_list, finemapped_studies$study, finemapped_studies$cis_trans),
  ]
  pruned <- suppressMessages(
    prune_poor_finemapping_results(finemapped_studies, coloc_results, ld_block)
  )
  finemapped_studies <- pruned$finemapped_studies
  ignored_studies <- finemapped_studies$unique_study_id[finemapped_studies$ignore]
  # a pair without an H4 (not colocalised, as nothing overlapped) is ignored by the coloc step
  coloc_results <- pruned$coloc_results |>
    dplyr::filter(
      !is.na(h4) & !ignore & !unique_study_a %in% ignored_studies & !unique_study_b %in% ignored_studies
    )
  rm(pruned)

  baseline <- vroom::vroom(paths$clustered, show_col_types = FALSE)
  if (!"rescue_type" %in% names(baseline)) baseline$rescue_type <- rep("none", nrow(baseline))
  # a block without clusters has a file with only a header, which is read as character columns
  baseline <- baseline |>
    dplyr::filter(rescue_type == "none") |>
    dplyr::mutate(component = as.integer(component), h4_connectedness = as.numeric(h4_connectedness))

  rescued <- lapply(seq_len(nrow(cutoffs)), function(i) {
    rescue_min_connectedness <<- cutoffs$connectedness[i]
    rescue_satellite_min_coverage <<- cutoffs$coverage[i]
    result <- rescue_low_power_studies(coloc_results, igraph_results$unpruned_graph, baseline, finemapped_studies)
    return(list(
      members = dplyr::filter(result$coloc_groups, rescue_type != "none") |>
        dplyr::mutate(cutoffs = cutoffs$cutoffs[i], ld_block = ld_block),
      log = dplyr::mutate(result$rescue_log, cutoffs = cutoffs$cutoffs[i], ld_block = ld_block),
      raw_h4_components = result$raw_h4_components
    ))
  })

  # The two graphs before any clustering: every H4 link, and those left by the p-value cut
  raw_h4_components <- rescued[[1]]$raw_h4_components
  after_cut <- igraph::components(igraph_results$unpruned_graph)$membership
  after_cut <- data.frame(unique_study_id = as.character(names(after_cut)), component = as.integer(after_cut))
  return(list(
    p_value_cut = data.frame(
      tested_pairs = nrow(coloc_results),
      h4_pairs = sum(coloc_results$h4 >= posterior_prob_h4_threshold),
      h4_pairs_after_cut = igraph::ecount(igraph_results$unpruned_graph),
      credible_sets_with_h4 = nrow(raw_h4_components),
      credible_sets_after_cut = nrow(after_cut),
      credible_sets_clustered = nrow(baseline)
    ),
    graphs = dplyr::bind_rows(raw_h4 = raw_h4_components, after_p_value_cut = after_cut, .id = "graph") |>
      dplyr::mutate(ld_block = ld_block),
    baseline = dplyr::select(baseline, unique_study_id, component, ld_block, h4_connectedness),
    members = dplyr::bind_rows(lapply(rescued, `[[`, "members")),
    log = dplyr::bind_rows(lapply(rescued, `[[`, "log"))
  ))
}

rds_files <- Sys.glob(glue::glue("{ld_block_data_dir}EUR/*/*/igraph_clustered_results.rds"))
ld_blocks <- sub(paste0("^", ld_block_data_dir), "", dirname(rds_files))
if (!is.na(args$n_blocks)) {
  set.seed(1)
  ld_blocks <- sample(ld_blocks, args$n_blocks)
}
# largest first, so the last cores to finish aren't on the biggest blocks
pairwise_sizes <- file.size(vapply(ld_blocks, function(b) ld_block_file_paths(b)$coloc_pairwise, character(1)))
ld_blocks <- ld_blocks[order(-pairwise_sizes)]

message("Running ", nrow(cutoffs), " sets of cutoffs on ", length(ld_blocks), " LD blocks")
results <- parallel::mclapply(ld_blocks, benchmark_block, mc.cores = args$cores, mc.preschedule = FALSE)
failed <- vapply(results, function(result) is.null(result) || inherits(result, "try-error"), logical(1))
if (any(failed)) {
  stop("Failed on ", sum(failed), " LD blocks: ", paste(utils::head(ld_blocks[failed]), collapse = ", "))
}
baseline <- dplyr::bind_rows(lapply(results, `[[`, "baseline"))
members <- dplyr::bind_rows(lapply(results, `[[`, "members"))
rescue_log <- dplyr::bind_rows(lapply(results, `[[`, "log"))
graphs <- dplyr::bind_rows(lapply(results, `[[`, "graphs"))
write_panel_table(
  dplyr::bind_rows(lapply(results, `[[`, "p_value_cut")) |> dplyr::summarise(dplyr::across(dplyr::everything(), sum)),
  "rescue_benchmark_p_value_cut", args$out_dir
)
rm(results)
data.table::fwrite(members, file.path(args$out_dir, "rescue_benchmark_members.tsv.gz"), sep = "\t")

# Groups of 2 are only used to compare group sizes
group_sizes <- rescue_log |>
  dplyr::filter(rescue_type == "new_group") |>
  dplyr::group_by(cutoffs, size = final_size) |>
  dplyr::summarise(groups = dplyr::n(), credible_sets = sum(final_size), .groups = "drop")
write_panel_table(group_sizes, "rescue_benchmark_group_sizes", args$out_dir)
small_groups <- dplyr::filter(rescue_log, rescue_type == "new_group" & final_size < 3) |>
  dplyr::distinct(cutoffs, ld_block, component)
members <- dplyr::anti_join(members, small_groups, by = c("cutoffs", "ld_block", "component"))
rescue_log <- dplyr::anti_join(rescue_log, small_groups, by = c("cutoffs", "ld_block", "component"))

baseline_clusters <- baseline |>
  dplyr::group_by(ld_block, component) |>
  dplyr::summarise(size = dplyr::n(), h4_connectedness = h4_connectedness[1], .groups = "drop")

connectedness_summary <- function(connectedness) {
  return(data.frame(
    clusters = length(connectedness),
    mean_connectedness = mean(connectedness),
    median_connectedness = median(connectedness),
    percent_at_least_0.85 = 100 * mean(connectedness >= 0.85)
  ))
}
cluster_rows <- lapply(cutoffs$cutoffs, function(set) {
  new_groups <- dplyr::filter(rescue_log, cutoffs == set & rescue_type == "new_group")
  satellites <- dplyr::filter(rescue_log, cutoffs == set & rescue_type == "satellite")
  after <- dplyr::left_join(baseline_clusters, satellites, by = c("ld_block", "component"))
  strong_changed <- dplyr::filter(satellites, n_added > 0 & baseline_connectedness >= 0.85)
  return(cbind(
    data.frame(
      cutoffs = set,
      new_groups = nrow(new_groups),
      new_group_credible_sets = sum(new_groups$final_size),
      satellites = sum(satellites$n_added),
      satellites_rejected = sum(satellites$n_rejected),
      clusters_with_satellites = sum(satellites$n_added > 0)
    ),
    connectedness_summary(c(
      dplyr::coalesce(after$final_connectedness, after$h4_connectedness), new_groups$final_connectedness
    )),
    data.frame(
      percent_strong_lowered = 100 * mean(
        strong_changed$final_connectedness < strong_changed$baseline_connectedness - 1e-9
      ),
      mean_strong_before = mean(strong_changed$baseline_connectedness),
      mean_strong_after = mean(strong_changed$final_connectedness)
    )
  ))
}) |>
  dplyr::bind_rows()
write_panel_table(
  dplyr::bind_rows(
    cbind(data.frame(cutoffs = "no rescue"), connectedness_summary(baseline_clusters$h4_connectedness)),
    cluster_rows
  ),
  "rescue_benchmark_clusters", args$out_dir
)

connectedness_bins <- function(connectedness) {
  return(cut(
    connectedness, c(-Inf, 0.3, 0.5, 0.7, 0.85, Inf),
    labels = c("<0.3", "0.3-0.5", "0.5-0.7", "0.7-0.85", ">=0.85"), right = FALSE
  ))
}
by_connectedness <- tidyr::expand_grid(cutoffs = cutoffs$cutoffs, baseline_clusters) |>
  dplyr::left_join(
    dplyr::filter(rescue_log, rescue_type == "satellite"),
    by = c("cutoffs", "ld_block", "component")
  ) |>
  dplyr::mutate(
    n_added = dplyr::coalesce(n_added, 0L),
    n_rejected = dplyr::coalesce(n_rejected, 0),
    change = final_connectedness - baseline_connectedness
  ) |>
  dplyr::group_by(cutoffs, baseline_connectedness = connectedness_bins(h4_connectedness)) |>
  dplyr::summarise(
    clusters = dplyr::n(),
    clusters_changed = sum(n_added > 0),
    percent_changed = 100 * mean(n_added > 0),
    satellites = sum(n_added),
    satellites_rejected = sum(n_rejected),
    mean_change = mean(change[n_added > 0]),
    .groups = "drop"
  )
write_panel_table(by_connectedness, "rescue_benchmark_by_connectedness", args$out_dir)

# T-I pair support with and without each kind of rescued study
ti_pairs <- data.table::fread(file.path(ti_pairs_data_dir, "GPMAP_T-Ipairs_allmatchedstudies.tsv"))
clinical_pairs <- data.table::fread(file.path(ti_pairs_data_dir, "GPMAP_T-Ipairs_unique.tsv")) |>
  dplyr::filter(combined_max_phase != "Preclinical") |>
  # still in development in its highest phase, so whether it will succeed isn't known
  dplyr::mutate(ongoing = combined_max_phase != "Launched" & !active_max_phase %in% c("", NA))
gene_info <- vroom::vroom(file.path(variant_annotation_dir, "gene_info.tsv"), show_col_types = FALSE)
studies <- data.table::fread(
  file.path(versioned_results_dir, "studies_processed.tsv.gz"),
  select = c("study_name", "data_type", "gene", "ensg")
) |>
  dplyr::mutate(
    is_coding_qtl = data_type != data_types$methylation &
      ensg %in% gene_info$ensembl_id[gene_info$gene_biotype %in% "protein_coding"]
  )
extractions <- data.table::fread(
  file.path(versioned_results_dir, "study_extractions.tsv.gz"),
  select = c("unique_study_id", "cis_trans", "min_p")
)
annotate_members <- function(rows) {
  extraction_rows <- match(rows$unique_study_id, extractions$unique_study_id)
  annotated <- rows |>
    dplyr::mutate(cis_trans = extractions$cis_trans[extraction_rows], min_p = extractions$min_p[extraction_rows]) |>
    dplyr::mutate(
      study = sub("_EUR.*", "", unique_study_id),
      data_type = studies$data_type[match(study, studies$study_name)],
      gene = studies$gene[match(study, studies$study_name)],
      is_coding_qtl = studies$is_coding_qtl[match(study, studies$study_name)] %in% TRUE,
      coloc_group_id = paste(ld_block, component)
    )
  return(annotated)
}
baseline <- dplyr::mutate(annotate_members(baseline), rescue_type = "none")
members <- annotate_members(members)
graphs <- annotate_members(graphs)

pair_support <- function(clusters) {
  tier <- cluster_tier_support(ti_pairs, clusters)
  return(data.frame(
    any = clinical_pairs$ti_uid %in% ti_pairs$ti_uid[tier$GC_support],
    cis = clinical_pairs$ti_uid %in% ti_pairs$ti_uid[tier$GC_support & !tier$trans_only_support]
  ))
}
no_rescue <- pair_support(baseline)

# Relative success of some of the pairs compared with others, without the ongoing pairs and with them as failures
success_rows <- function(supported, unsupported) {
  return(lapply(c(finished = "finished", all = "all"), function(trials) {
    used <- (supported | unsupported) & (trials == "all" | !clinical_pairs$ongoing)
    return(rs_from_table(table(supported[used], clinical_pairs$succ[used])))
  }) |> dplyr::bind_rows(.id = "trials"))
}

# As in figure 6h, each tier is compared with the phase I+ pairs that it and the clusters without rescue don't support.
# Trans QTLs don't count at all in the cis evidence, so a pair with only trans support is an unsupported one there
tier_rows <- function(set, tier, clusters) {
  support <- pair_support(clusters)
  no_cis <- !support$cis & !no_rescue$cis
  no_support <- !support$any & !no_rescue$any
  trans_only <- support$any & !support$cis
  return(dplyr::bind_rows(
    cis = success_rows(support$cis, no_cis),
    new_cis = success_rows(support$cis & !no_rescue$cis, no_cis),
    trans_only = success_rows(trans_only, no_support),
    new_trans_only = success_rows(trans_only & !no_rescue$any, no_support),
    any = success_rows(support$any, no_support),
    .id = "evidence"
  ) |>
    dplyr::mutate(cutoffs = set, tier = tier, .before = 1))
}

# As in figure 6e, but with each target's score worked out from the clusters tested: the other protein-coding genes with
# a cis QTL in the same clusters. A supported pair is compared with the unsupported pairs in the same bin.
# Scores are the DB's cis_gws and cis_all, from genome-wide significant credible sets or from all of them
pleiotropy_rows <- function(set, clusters) {
  clusters <- dplyr::filter(clusters, !cis_trans %in% "trans")
  return(dplyr::bind_rows(
    cis_gws = pleiotropy_score_rows(set, clusters, dplyr::filter(clusters, min_p <= genome_wide_p_value_threshold)),
    cis_all = pleiotropy_score_rows(set, clusters, clusters),
    .id = "score"
  ))
}
pleiotropy_score_rows <- function(set, clusters, scored_clusters) {
  cluster_genes <- scored_clusters |>
    dplyr::filter(is_coding_qtl) |>
    dplyr::distinct(coloc_group_id, gene)
  scores <- cluster_genes |>
    dplyr::filter(gene %in% clinical_pairs$target) |>
    dplyr::rename(target = gene) |>
    dplyr::inner_join(cluster_genes, by = "coloc_group_id", relationship = "many-to-many") |>
    dplyr::group_by(target) |>
    dplyr::summarise(score = dplyr::n_distinct(gene) - 1) |>
    dplyr::ungroup()
  support <- pair_support(clusters)$cis
  pair_scores <- scores$score[match(clinical_pairs$target, scores$target)]
  bins <- data.frame(
    pleiotropy = c("0-1", "2-5", "6-15", ">15", "0-5", ">5"),
    lowest = c(0, 2, 6, 16, 0, 6),
    highest = c(1, 5, 15, Inf, 5, Inf)
  )
  return(lapply(seq_len(nrow(bins)), function(i) {
    used <- dplyr::between(pair_scores, bins$lowest[i], bins$highest[i]) %in% TRUE
    return(cbind(
      data.frame(
        cutoffs = set,
        pleiotropy = bins$pleiotropy[i],
        targets = sum(dplyr::between(scores$score, bins$lowest[i], bins$highest[i])),
        median_score_all_targets = median(scores$score)
      ),
      success_rows(support & used, !support & used)
    ))
  }) |> dplyr::bind_rows())
}

# What the clusters hold for the complex traits: those in a cluster, their clusters, and the genes with a cis QTL there
coverage_row <- function(set, tier, clusters) {
  trait_groups <- clusters |>
    dplyr::filter(data_type == data_types$phenotype) |>
    dplyr::distinct(study, coloc_group_id)
  trait_genes <- clusters |>
    dplyr::filter(is_coding_qtl & !cis_trans %in% "trans") |>
    dplyr::distinct(coloc_group_id, gene) |>
    dplyr::inner_join(trait_groups, by = "coloc_group_id", relationship = "many-to-many") |>
    dplyr::distinct(study, gene)
  return(data.frame(
    cutoffs = set,
    tier = tier,
    credible_sets = nrow(clusters),
    trans_credible_sets = sum(clusters$cis_trans %in% "trans"),
    traits = dplyr::n_distinct(trait_groups$study),
    trait_clusters = nrow(trait_groups),
    traits_with_a_gene = dplyr::n_distinct(trait_genes$study),
    trait_gene_links = nrow(trait_genes)
  ))
}

rescue_tiers <- list(new_group = "new_group", satellite = "satellite", both = c("new_group", "satellite"))
ti_rows <- parallel::mclapply(cutoffs$cutoffs, mc.cores = nrow(cutoffs), FUN = function(set) {
  set_members <- dplyr::filter(members, cutoffs == set)
  support_rows <- lapply(names(rescue_tiers), function(tier) {
    added <- dplyr::filter(set_members, rescue_type %in% rescue_tiers[[tier]])
    return(tier_rows(set, tier, dplyr::bind_rows(baseline, added)))
  })
  coverage_rows <- lapply(names(rescue_tiers), function(tier) {
    added <- dplyr::filter(set_members, rescue_type %in% rescue_tiers[[tier]])
    return(coverage_row(set, tier, dplyr::bind_rows(baseline, added)))
  })
  return(list(
    support = dplyr::bind_rows(support_rows),
    coverage = dplyr::bind_rows(coverage_rows),
    pleiotropy = pleiotropy_rows(set, dplyr::bind_rows(baseline, set_members))
  ))
})
write_panel_table(
  dplyr::bind_rows(
    tier_rows("no rescue", "none", baseline),
    tier_rows("no rescue", "raw_h4_graph", dplyr::filter(graphs, graph == "raw_h4")),
    tier_rows("no rescue", "h4_graph_after_p_value_cut", dplyr::filter(graphs, graph == "after_p_value_cut")),
    lapply(ti_rows, `[[`, "support")
  ),
  "rescue_benchmark_ti_pairs", args$out_dir
)
write_panel_table(
  dplyr::bind_rows(coverage_row("no rescue", "none", baseline), lapply(ti_rows, `[[`, "coverage")),
  "rescue_benchmark_coverage", args$out_dir
)
write_panel_table(
  dplyr::bind_rows(pleiotropy_rows("no rescue", baseline), lapply(ti_rows, `[[`, "pleiotropy")),
  "rescue_benchmark_ti_pairs_by_pleiotropy", args$out_dir
)
