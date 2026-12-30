cluster_step <- "cluster_studies_in_ld_block.R"

run_cluster <- function(paths, ...) {
  return(run_step(
    cluster_step,
    "--ld_block", fixture_block,
    "--completed_output_file", paths$clustering_complete,
    ...
  ))
}

cluster_snps <- c("1:1000_A_G", "1:2000_A_G", "1:3000_A_G")
clustered_columns <- c(
  "unique_study_id", "component", "ld_block", "snp", "h4_connectedness", "h3_connectedness", "rescue_type"
)
# above the ~1.24e-7 p-value cut, so these studies' H4 links are removed before clustering
low_power_p <- 1e-6

#' Writes a synthetic finemapped_studies.tsv (with small LBF files) and coloc_pairwise_results.tsv.gz.
#' studies: unique_study_id, study, min_p, bp, and an lbf list column over cluster_snps
#' pairs: a, b, h4 (and optionally ignore)
write_cluster_inputs <- function(studies, pairs) {
  files <- vapply(seq_len(nrow(studies)), function(i) {
    lbf_gwas <- data.frame(SNP = cluster_snps, LBF = studies$lbf[[i]])
    return(place_study(studies$study[i], "finemapped", lbf_gwas, paste0(studies$unique_study_id[i], ".tsv.gz")))
  }, character(1))

  finemapped <- data.frame(
    study = studies$study,
    unique_study_id = studies$unique_study_id,
    ld_block = fixture_block,
    variant_type = variant_types$common,
    file = files,
    ancestry = "EUR",
    chr = "1",
    bp = studies$bp,
    snp = cluster_snps[1],
    p_value_threshold = lowest_p_value_threshold,
    min_p = studies$min_p,
    category = study_categories$continuous,
    sample_size = fixture_sample_size,
    cis_trans = NA,
    finemap_message = "success",
    first_finemap_num_results = NA,
    second_finemap_num_results = NA,
    qc_step_run = FALSE,
    snps_removed_by_qc = NA,
    time_taken = "00:00:01",
    svg_file = NA,
    file_with_lbfs = NA,
    ignore = FALSE,
    coverage = coverage_types$dense
  )
  write_index(finemapped, "finemapped")

  if (!"ignore" %in% colnames(pairs)) pairs$ignore <- FALSE
  study_of <- setNames(studies$study, studies$unique_study_id)
  coloc_results <- data.frame(
    unique_study_a = pairs$a,
    study_a = unname(study_of[pairs$a]),
    unique_study_b = pairs$b,
    study_b = unname(study_of[pairs$b]),
    bp_distance = 0,
    ignore = pairs$ignore,
    false_positive = FALSE,
    false_negative = FALSE,
    nsnps = 1000,
    PP.H0.abf = 0,
    PP.H1.abf = 0,
    PP.H2.abf = 0,
    PP.H3.abf = ifelse(is.na(pairs$h4), NA, 1 - pairs$h4),
    PP.H4.abf = pairs$h4,
    h4 = pairs$h4,
    ld_block = fixture_block
  )
  vroom::vroom_write(coloc_results, ld_block_file_paths(fixture_block)$coloc_pairwise)
  return(invisible(NULL))
}

make_studies <- function(ids, studies = ids, min_p = 1e-10, bp = 1000, lbf = NULL) {
  if (is.null(lbf)) lbf <- rep(list(c(5, 1, 0)), length(ids))
  result <- data.frame(unique_study_id = ids, study = studies, min_p = min_p, bp = bp)
  result$lbf <- lbf
  return(result)
}

clique_pairs <- function(ids, h4 = 0.95) {
  combinations <- utils::combn(ids, 2)
  return(data.frame(a = combinations[1, ], b = combinations[2, ], h4 = h4))
}

read_clusters <- function(paths) {
  return(read_tsv(paths$clustered) |> dplyr::arrange(unique_study_id))
}

component_of <- function(clusters, id) {
  return(clusters$component[clusters$unique_study_id == id])
}

rescue_type_of <- function(clusters, id) {
  return(clusters$rescue_type[clusters$unique_study_id == id])
}

#' Every pair of one low-power study with each of the given studies
satellite_pairs <- function(id, ids, h4 = 0.95) {
  return(data.frame(a = id, b = ids, h4 = h4))
}

test_that("cluster: two separate groups of colocalising studies become two components", {
  paths <- local_block()
  ids <- paste0("s", 1:7)
  studies <- make_studies(ids, lbf = list(
    c(5, 4, 0), c(0, 4, 1), c(1, 3, 0),
    c(0, 1, 9), c(0, 2, 8), c(1, 0, 7),
    c(9, 0, 0)
  ))
  pairs <- dplyr::bind_rows(
    clique_pairs(c("s1", "s2", "s3")),
    clique_pairs(c("s4", "s5", "s6")),
    data.frame(a = c("s1", "s3", "s7"), b = c("s4", "s6", "s1"), h4 = c(0.1, 0.2, 0.1))
  )
  pairs$h4[pairs$a == "s1" & pairs$b == "s3"] <- 0.5
  write_cluster_inputs(studies, pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)

  clusters <- read_clusters(paths)
  expect_equal(colnames(clusters), clustered_columns)
  # s7 only has a weak coloc with s1, so is dropped as a singleton
  expect_equal(clusters$unique_study_id, paste0("s", 1:6))
  expect_equal(length(unique(clusters$component)), 2)
  expect_equal(length(unique(clusters$component[clusters$unique_study_id %in% c("s1", "s2", "s3")])), 1)
  expect_false(component_of(clusters, "s1") == component_of(clusters, "s4"))

  # the cluster SNP is the one with the highest summed LBF, not each study's own top SNP
  expect_equal(unique(clusters$snp[clusters$unique_study_id %in% c("s1", "s2", "s3")]), cluster_snps[2])
  expect_equal(unique(clusters$snp[clusters$unique_study_id %in% c("s4", "s5", "s6")]), cluster_snps[3])
  expect_equal(unique(clusters$h4_connectedness[clusters$unique_study_id == "s1"]), 2 / 3)
  expect_equal(unique(clusters$h4_connectedness[clusters$unique_study_id == "s4"]), 1)

  # s1 and s3 end up in the same cluster without colocalising with each other
  coloc_results <- read_tsv(paths$coloc_pairwise)
  expect_true(coloc_results$false_negative[coloc_results$unique_study_a == "s1" & coloc_results$unique_study_b == "s3"])
  expect_equal(sum(coloc_results$false_negative), 1)
  expect_true(file.exists(paths$igraph_clustered))
})

test_that("cluster: a single group of colocalising studies becomes one component", {
  paths <- local_block()
  write_cluster_inputs(make_studies(c("s1", "s2", "s3")), clique_pairs(c("s1", "s2", "s3")))

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)

  clusters <- read_clusters(paths)
  expect_equal(clusters$unique_study_id, c("s1", "s2", "s3"))
  expect_true(all(clusters$component == 1))
})

test_that("cluster: an edge bridging two communities is pruned and marked as a false positive", {
  paths <- local_block()
  ids <- paste0("s", 1:8)
  pairs <- dplyr::bind_rows(
    clique_pairs(c("s1", "s2", "s3")),
    clique_pairs(c("s4", "s5", "s6")),
    clique_pairs(c("s7", "s8")),
    data.frame(a = "s3", b = "s4", h4 = 0.95)
  )
  write_cluster_inputs(make_studies(ids), pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)

  clusters <- read_clusters(paths)
  expect_false(component_of(clusters, "s3") == component_of(clusters, "s4"))
  coloc_results <- read_tsv(paths$coloc_pairwise)
  expect_true(coloc_results$false_positive[coloc_results$unique_study_a == "s3" & coloc_results$unique_study_b == "s4"])
  expect_equal(sum(coloc_results$false_positive), 1)
})

test_that("cluster: of two credible sets from one study in a cluster, the most significant is kept", {
  paths <- local_block()
  ids <- c("study_x_1", "study_x_2", "s2", "s3", "s4", "s5")
  studies <- make_studies(
    ids,
    studies = c("study_x", "study_x", "s2", "s3", "s4", "s5"),
    min_p = c(1e-10, 1e-20, 1e-10, 1e-10, 1e-10, 1e-10)
  )
  pairs <- dplyr::bind_rows(
    clique_pairs(c("study_x_1", "s2", "s3")),
    clique_pairs(c("study_x_2", "s2", "s3")),
    clique_pairs(c("s4", "s5")),
    data.frame(a = "study_x_1", b = "study_x_2", h4 = 0.1)
  ) |> dplyr::distinct(a, b, .keep_all = TRUE)
  write_cluster_inputs(studies, pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)
  clusters <- read_clusters(paths)
  expect_true("study_x_2" %in% clusters$unique_study_id)
  expect_false("study_x_1" %in% clusters$unique_study_id)
})

test_that("cluster: when credible sets from one study tie on min_p (both 0), the lowest bp is kept", {
  paths <- local_block()
  ids <- c("study_x_1", "study_x_2", "s2", "s3", "s4", "s5")
  studies <- make_studies(
    ids,
    studies = c("study_x", "study_x", "s2", "s3", "s4", "s5"),
    min_p = c(0, 0, 1e-10, 1e-10, 1e-10, 1e-10),
    bp = c(2000, 1000, 1000, 1000, 1000, 1000)
  )
  pairs <- dplyr::bind_rows(
    clique_pairs(c("study_x_1", "s2", "s3")),
    clique_pairs(c("study_x_2", "s2", "s3")),
    clique_pairs(c("s4", "s5")),
    data.frame(a = "study_x_1", b = "study_x_2", h4 = 0.1)
  ) |> dplyr::distinct(a, b, .keep_all = TRUE)
  write_cluster_inputs(studies, pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)
  clusters <- read_clusters(paths)
  expect_true("study_x_2" %in% clusters$unique_study_id)
  expect_false("study_x_1" %in% clusters$unique_study_id)
})

test_that("cluster: duplicate credible sets from one study are pruned when there is only one component", {
  paths <- local_block()
  ids <- c("study_x_1", "study_x_2", "s2", "s3")
  studies <- make_studies(ids, studies = c("study_x", "study_x", "s2", "s3"), min_p = c(1e-10, 1e-20, 1e-10, 1e-10))
  pairs <- dplyr::bind_rows(
    clique_pairs(c("study_x_1", "s2", "s3")),
    clique_pairs(c("study_x_2", "s2", "s3")),
    data.frame(a = "study_x_1", b = "study_x_2", h4 = 0.1)
  ) |> dplyr::distinct(a, b, .keep_all = TRUE)
  write_cluster_inputs(studies, pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)
  clusters <- read_clusters(paths)
  expect_equal(clusters$unique_study_id, c("s2", "s3", "study_x_2"))
  expect_true(all(clusters$component == 1))

  # the removed credible set's colocalising edges are marked as false positives
  coloc_results <- read_tsv(paths$coloc_pairwise)
  removed_pairs <- coloc_results$unique_study_a == "study_x_1" | coloc_results$unique_study_b == "study_x_1"
  expect_true(all(coloc_results$false_positive[removed_pairs & coloc_results$h4 > 0.8]))
})

test_that("cluster: credible sets of one study that colocalise with each other drop the weaker one", {
  paths <- local_block()
  ids <- c("study_x_1", "study_x_2", "s2", "s3")
  studies <- make_studies(ids, studies = c("study_x", "study_x", "s2", "s3"), min_p = c(1e-20, 1e-8, 1e-10, 1e-10))
  write_cluster_inputs(studies, clique_pairs(ids))

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)

  clusters <- read_clusters(paths)
  expect_equal(clusters$unique_study_id, c("s2", "s3", "study_x_1"))
  coloc_results <- read_tsv(paths$coloc_pairwise)
  same_study_pair <- coloc_results$unique_study_a == "study_x_1" & coloc_results$unique_study_b == "study_x_2"
  expect_true(coloc_results$ignore[same_study_pair])
})

test_that("cluster: a group of low-power studies that all colocalise becomes its own component", {
  paths <- local_block()
  strong <- c("s1", "s2", "s3")
  weak <- c("w1", "w2", "w3")
  studies <- make_studies(c(strong, weak), min_p = rep(c(1e-10, low_power_p), each = 3))
  pairs <- dplyr::bind_rows(clique_pairs(strong), clique_pairs(weak), satellite_pairs("w1", strong, h4 = 0.1))
  write_cluster_inputs(studies, pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)

  clusters <- read_clusters(paths)
  expect_equal(clusters$unique_study_id, c(strong, weak))
  expect_equal(clusters$rescue_type, rep(c("none", "new_group"), each = 3))
  expect_equal(length(unique(clusters$component[clusters$rescue_type == "new_group"])), 1)
  expect_false(component_of(clusters, "s1") == component_of(clusters, "w1"))

  igraph_results <- readRDS(paths$igraph_clustered)
  expect_setequal(igraph_results$raw_h4_components$unique_study_id, c(strong, weak))
  expect_equal(length(unique(igraph_results$raw_h4_components$component)), 2)
  expect_equal(igraph_results$rescue_log$rescue_type, "new_group")
  expect_equal(igraph_results$rescue_log$final_connectedness, 1)
})

test_that("cluster: a block with only low-power studies still gets its group", {
  paths <- local_block()
  weak <- c("w1", "w2", "w3")
  write_cluster_inputs(make_studies(weak, min_p = low_power_p), clique_pairs(weak))

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)

  clusters <- read_clusters(paths)
  expect_equal(clusters$unique_study_id, weak)
  expect_true(all(clusters$component == 1))
  expect_true(all(clusters$rescue_type == "new_group"))
  expect_true(all(clusters$snp == cluster_snps[1]))
})

test_that("cluster: a low-power group still forms when its studies also colocalise with part of a cluster", {
  paths <- local_block()
  strong <- paste0("s", 1:5)
  weak <- c("w1", "w2", "w3")
  studies <- make_studies(c(strong, weak, "w4"), min_p = rep(c(1e-10, low_power_p), c(5, 4)))
  pairs <- dplyr::bind_rows(
    clique_pairs(strong),
    clique_pairs(c(weak, "w4")),
    satellite_pairs("w1", strong, h4 = c(0.95, 0.1, 0.1, 0.1, 0.1)),
    satellite_pairs("w2", strong, h4 = c(0.95, 0.95, 0.1, 0.1, 0.1)),
    # w4 fits the cluster, so it joins that and not the group
    satellite_pairs("w4", strong)
  )
  write_cluster_inputs(studies, pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)

  clusters <- read_clusters(paths)
  expect_equal(clusters$unique_study_id, c(strong, weak, "w4"))
  expect_equal(clusters$rescue_type, rep(c("none", "new_group", "satellite"), c(5, 3, 1)))
  expect_equal(component_of(clusters, "w4"), component_of(clusters, "s1"))
  expect_equal(length(unique(clusters$component)), 2)
  expect_equal(unique(clusters$h4_connectedness), 1)
})

test_that("cluster: low-power groups that are loosely connected, too small or repeat a study are not rescued", {
  paths <- local_block()
  strong <- c("s1", "s2", "s3")
  weak <- c("path_1", "path_2", "path_3", "pair_1", "pair_2", "repeat_1", "repeat_2", "repeat_3", "repeat_4")
  studies <- make_studies(
    c(strong, weak),
    studies = c(strong, weak[1:8], "repeat_1"),
    min_p = c(rep(1e-10, 3), rep(low_power_p, 9))
  )
  pairs <- dplyr::bind_rows(
    clique_pairs(strong),
    # connectedness 2/3
    data.frame(a = c("path_1", "path_2", "path_1"), b = c("path_2", "path_3", "path_3"), h4 = c(0.95, 0.95, 0.1)),
    clique_pairs(c("pair_1", "pair_2")),
    clique_pairs(c("repeat_1", "repeat_2", "repeat_3")),
    satellite_pairs("repeat_4", c("repeat_2", "repeat_3"))
  )
  write_cluster_inputs(studies, pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)
  expect_equal(read_clusters(paths)$unique_study_id, strong)
})

test_that("cluster: a low-power study that colocalises with a whole cluster joins it, without moving its SNP", {
  paths <- local_block()
  strong <- c("s1", "s2", "s3")
  studies <- make_studies(
    c(strong, "w1"),
    min_p = c(rep(1e-10, 3), low_power_p),
    lbf = list(c(1, 5, 0), c(1, 5, 0), c(1, 5, 0), c(0, 0, 100))
  )
  pairs <- dplyr::bind_rows(clique_pairs(strong), satellite_pairs("w1", strong))
  pairs$h4[pairs$a == "s1" & pairs$b == "s3"] <- 0.5
  write_cluster_inputs(studies, pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)

  clusters <- read_clusters(paths)
  expect_equal(clusters$unique_study_id, c(strong, "w1"))
  expect_equal(clusters$rescue_type, c("none", "none", "none", "satellite"))
  expect_true(all(clusters$component == 1))
  expect_equal(unique(clusters$h4_connectedness), 5 / 6)
  expect_equal(unique(clusters$snp), cluster_snps[2])

  rescue_log <- readRDS(paths$igraph_clustered)$rescue_log
  expect_equal(rescue_log$baseline_connectedness, 2 / 3)
  expect_equal(rescue_log$final_connectedness, 5 / 6)
  expect_equal(rescue_log$n_added, 1)
})

test_that("cluster: a satellite that would lower a strong cluster's connectedness below 0.85 is rejected", {
  paths <- local_block()
  studies <- make_studies(c("s1", "s2", "w1", "w2"), min_p = c(1e-10, 1e-10, 1e-6, 5e-7))
  # both satellites colocalise with the whole cluster, but not with each other: 5 of 6 pairs is below 0.85
  pairs <- dplyr::bind_rows(clique_pairs(c("s1", "s2", "w1", "w2")))
  pairs$h4[pairs$a == "w1" & pairs$b == "w2"] <- 0.1
  write_cluster_inputs(studies, pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)

  # w2 has the lower min_p, so it is tried first
  clusters <- read_clusters(paths)
  expect_equal(clusters$unique_study_id, c("s1", "s2", "w2"))
  expect_equal(rescue_type_of(clusters, "w2"), "satellite")
  expect_equal(unique(clusters$h4_connectedness), 1)
  expect_equal(readRDS(paths$igraph_clustered)$rescue_log$n_rejected, 1)
})

test_that("cluster: a loosely connected cluster only gains satellites that cover at least 0.85 of its members", {
  paths <- local_block()
  strong <- paste0("s", 0:9)
  studies <- make_studies(c(strong, "w1", "w2"), min_p = c(rep(1e-10, 10), low_power_p, low_power_p))
  # a ring where each study colocalises with its two nearest on both sides: 20 of 45 pairs
  pairs <- clique_pairs(strong, h4 = 0.1)
  ring_distance <- as.integer(sub("s", "", pairs$b)) - as.integer(sub("s", "", pairs$a))
  pairs$h4[ring_distance %in% c(1, 2, 8, 9)] <- 0.95
  pairs <- dplyr::bind_rows(
    pairs,
    satellite_pairs("w1", strong, h4 = rep(c(0.95, 0.1), c(9, 1))),
    satellite_pairs("w2", strong, h4 = rep(c(0.95, 0.1), c(8, 2)))
  )
  write_cluster_inputs(studies, pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)

  clusters <- read_clusters(paths)
  expect_equal(clusters$unique_study_id, c(strong, "w1"))
  expect_equal(unique(clusters$h4_connectedness), 29 / 55)
  expect_equal(readRDS(paths$igraph_clustered)$rescue_log$baseline_connectedness, 20 / 45)
})

test_that("cluster: a low-power study joins no cluster if it fits two, or if its study is already in the cluster", {
  paths <- local_block()
  strong <- paste0("s", 0:9)
  ids <- c(strong, "w1", "s0_weak")
  studies <- make_studies(ids, studies = c(ids[1:11], "s0"), min_p = c(rep(1e-10, 10), low_power_p, low_power_p))
  pairs <- dplyr::bind_rows(
    clique_pairs(strong[1:7]),
    clique_pairs(strong[8:10]),
    satellite_pairs("w1", strong),
    # 6 of the 7 studies in its cluster, so s0_weak fits it on coverage
    satellite_pairs("s0_weak", strong[2:7])
  )
  write_cluster_inputs(studies, pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)

  clusters <- read_clusters(paths)
  expect_equal(clusters$unique_study_id, strong)
  expect_true(all(clusters$rescue_type == "none"))
})

test_that("cluster: weak and missing H4 values do not join studies together", {
  paths <- local_block()
  ids <- paste0("s", 1:4)
  pairs <- data.frame(
    a = c("s1", "s1", "s1"),
    b = c("s2", "s3", "s4"),
    h4 = c(0.95, 0.79, NA),
    ignore = c(FALSE, FALSE, TRUE)
  )
  write_cluster_inputs(make_studies(ids), pairs)

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)
  expect_equal(read_clusters(paths)$unique_study_id, c("s1", "s2"))
})

test_that("cluster: --block_list removes pairs with blocked studies", {
  paths <- local_block()
  ids <- c("s1", "s2", "blocked_study")
  write_cluster_inputs(make_studies(ids), clique_pairs(ids))
  block_list_file <- file.path(pipeline_metadata_dir, "unit_block_list.csv")
  vroom::vroom_write(data.frame(id_pattern = "blocked*", cis_trans = NA), block_list_file, delim = ",")

  result <- run_cluster(paths, "--block_list", block_list_file)
  expect_step_succeeded(result, paths$clustering_complete)

  block_list_paths <- ld_block_file_paths(fixture_block, block_list = block_list_file)
  expect_equal(basename(block_list_paths$clustered), "clustered_results_unit.tsv.gz")
  expect_equal(read_clusters(block_list_paths)$unique_study_id, c("s1", "s2"))

  # the pairwise file is shared with the versions that do not block the study
  pairs <- read_tsv(paths$coloc_pairwise)
  expect_equal(nrow(pairs), 3)
  expect_equal(sum(pairs$study_a == "blocked_study" | pairs$study_b == "blocked_study"), 2)
})

test_that("cluster: --block_list blocks a study's trans credible set but keeps its cis one in the same block", {
  paths <- local_block()
  strong <- paste0("s", 1:4)
  # qtl_2 is low-power, so would join s1-s4 as a satellite if its pairs were kept
  studies <- make_studies(
    c(strong, "qtl_1", "qtl_2", "c1", "c2"),
    c(strong, "qtl", "qtl", "c1", "c2"),
    min_p = c(rep(1e-10, 5), low_power_p, 1e-10, 1e-10)
  )
  pairs <- dplyr::bind_rows(
    clique_pairs(strong),
    clique_pairs(c("qtl_1", "c1", "c2")),
    satellite_pairs("qtl_2", strong)
  )
  write_cluster_inputs(studies, pairs)
  finemapped <- read_tsv(paths$finemapped_studies) |>
    dplyr::mutate(cis_trans = dplyr::case_when(
      unique_study_id == "qtl_1" ~ "cis",
      unique_study_id == "qtl_2" ~ "trans"
    ))
  write_index(finemapped, "finemapped")
  block_list_file <- file.path(pipeline_metadata_dir, "unit_block_list.csv")
  vroom::vroom_write(data.frame(id_pattern = "qtl", cis_trans = "trans"), block_list_file, delim = ",")

  result <- run_cluster(paths, "--block_list", block_list_file)
  expect_step_succeeded(result, paths$clustering_complete)

  clusters <- read_clusters(ld_block_file_paths(fixture_block, block_list = block_list_file))
  expect_equal(clusters$unique_study_id, sort(c(strong, "qtl_1", "c1", "c2")))
  expect_equal(component_of(clusters, "qtl_1"), component_of(clusters, "c1"))
  expect_equal(nrow(read_tsv(paths$coloc_pairwise)), nrow(pairs))
})

test_that("cluster: a block with no coloc results writes an empty clustered file", {
  paths <- local_block()
  write_index(finemapped_fixture_rows(), "finemapped")

  result <- run_cluster(paths)
  expect_step_succeeded(result, paths$clustering_complete)
  clusters <- read_tsv(paths$clustered)
  expect_equal(nrow(clusters), 0)
  expect_equal(colnames(clusters), clustered_columns)
})
