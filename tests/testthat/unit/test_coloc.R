coloc_step <- "coloc_studies_in_ld_block.R"

run_coloc <- function(paths, ...) {
  return(run_step(
    coloc_step,
    "--ld_block", fixture_block,
    "--completed_output_file", paths$coloc_complete,
    ...
  ))
}

read_coloc <- function(paths) {
  return(read_tsv(paths$coloc_pairwise) |> dplyr::arrange(unique_study_a, unique_study_b))
}

unique_id <- function(study, cs = 1) {
  return(paste0(study, "_", fixture_block, "_", cs))
}

find_pair <- function(coloc_results, id_a, id_b) {
  return(dplyr::filter(
    coloc_results,
    (unique_study_a == id_a & unique_study_b == id_b) | (unique_study_a == id_b & unique_study_b == id_a)
  ))
}

test_that("coloc: pairs within 50kb (or from the same study) are colocalised", {
  paths <- local_block()
  write_index(finemapped_fixture_rows(), "finemapped")

  result <- run_coloc(paths)
  expect_step_succeeded(result, paths$coloc_complete)

  coloc_results <- read_coloc(paths)
  # study_a's second signal is >50kb from study_b and study_c, so is only compared with study_a's first signal
  expect_equal(nrow(coloc_results), 4)
  expect_equal(nrow(find_pair(coloc_results, unique_id("study_a", 2), unique_id("study_b"))), 0)
  expect_equal(nrow(find_pair(coloc_results, unique_id("study_a", 2), unique_id("study_c"))), 0)
  expect_equal(nrow(find_pair(coloc_results, unique_id("study_a", 1), unique_id("study_a", 2))), 1)

  shared <- find_pair(coloc_results, unique_id("study_a", 1), unique_id("study_b"))
  distinct <- find_pair(coloc_results, unique_id("study_a", 1), unique_id("study_c"))
  expect_gt(shared$h4, 0.8)
  expect_equal(shared$h4, shared$PP.H4.abf)
  expect_lt(distinct$h4, 0.2)
  expect_lt(find_pair(coloc_results, unique_id("study_a", 1), unique_id("study_a", 2))$h4, 0.2)
  expect_true(all(coloc_results$nsnps == 1254))
  expect_true(all(coloc_results$ld_block == fixture_block))
  expect_false(any(coloc_results$ignore))
})

test_that("coloc: pairs with too few shared SNPs are kept but ignored; duplicate and NA LBFs are dropped", {
  paths <- local_block()
  finemapped <- finemapped_fixture_rows(c("study_a", "study_b"))

  b_lbfs <- read_tsv(fixture_path("finemapped", "study_b_1.tsv.gz"))
  few_snps <- place_study("study_few_snps", "finemapped", b_lbfs[1:40, ], "study_few_snps_1.tsv.gz")
  messy <- dplyr::bind_rows(b_lbfs, b_lbfs[1:10, ])
  messy$LBF[500:504] <- NA
  messy_file <- place_study("study_messy", "finemapped", messy, "study_messy_1.tsv.gz")

  b_row <- dplyr::filter(finemapped, study == "study_b")
  extra_rows <- dplyr::bind_rows(
    dplyr::mutate(b_row, study = "study_few_snps", unique_study_id = unique_id("study_few_snps"), file = few_snps),
    dplyr::mutate(b_row, study = "study_messy", unique_study_id = unique_id("study_messy"), file = messy_file)
  )
  first_signal_of_a <- dplyr::filter(finemapped, study == "study_a" & grepl("_1$", unique_study_id))
  write_index(dplyr::bind_rows(first_signal_of_a, extra_rows), "finemapped")

  result <- run_coloc(paths)
  expect_step_succeeded(result, paths$coloc_complete)

  coloc_results <- read_coloc(paths)
  too_few <- find_pair(coloc_results, unique_id("study_a"), unique_id("study_few_snps"))
  expect_equal(nrow(too_few), 1)
  expect_true(too_few$ignore)
  expect_true(is.na(too_few$PP.H4.abf) && is.na(too_few$h4))

  messy_pair <- find_pair(coloc_results, unique_id("study_a"), unique_id("study_messy"))
  expect_equal(messy_pair$nsnps, 1254 - 5)
  expect_gt(messy_pair$h4, 0.8)
})

test_that("coloc: existing pairs are kept and only new pairs are colocalised", {
  paths <- local_block()
  write_index(finemapped_fixture_rows(), "finemapped")
  existing <- data.frame(
    unique_study_a = unique_id("study_a"), study_a = "study_a",
    unique_study_b = unique_id("study_b"), study_b = "study_b",
    bp_distance = 0, ignore = FALSE, false_positive = FALSE, false_negative = FALSE,
    nsnps = 1254, h4 = 0.123, PP.H4.abf = 0.123, ld_block = fixture_block
  )
  vroom::vroom_write(existing, paths$coloc_pairwise)

  result <- run_coloc(paths)
  expect_step_succeeded(result, paths$coloc_complete)

  coloc_results <- read_coloc(paths)
  expect_equal(nrow(coloc_results), 4)
  expect_equal(find_pair(coloc_results, unique_id("study_a"), unique_id("study_b"))$h4, 0.123)
  expect_true(any(grepl("Found 3 study pairs to coloc", result$output)))
})

test_that("coloc: only significant studies that are not ignored are compared", {
  for (left_out in c("not_significant", "ignored")) {
    paths <- local_block()
    finemapped <- finemapped_fixture_rows()
    if (left_out == "not_significant") {
      finemapped$min_p[finemapped$study == "study_c"] <- 0.01
    } else {
      finemapped$ignore[finemapped$study == "study_c"] <- TRUE
    }
    write_index(finemapped, "finemapped")

    result <- run_coloc(paths)
    expect_step_succeeded(result, paths$coloc_complete)
    coloc_results <- read_coloc(paths)
    expect_equal(nrow(coloc_results), 2, info = left_out)
    expect_false(any(coloc_results$study_a == "study_c" | coloc_results$study_b == "study_c"), info = left_out)
  }
})

test_that("coloc: --block_list excludes matching studies", {
  paths <- local_block()
  write_index(finemapped_fixture_rows(), "finemapped")
  block_list_file <- file.path(pipeline_metadata_dir, "unit_block_list.csv")
  vroom::vroom_write(data.frame(id_pattern = "study_c*", cis_trans = NA), block_list_file, delim = ",")

  result <- run_coloc(paths, "--block_list", block_list_file)
  expect_step_succeeded(result, paths$coloc_complete)
  coloc_results <- read_coloc(paths)
  expect_equal(nrow(coloc_results), 2)
  expect_false(any(coloc_results$study_a == "study_c" | coloc_results$study_b == "study_c"))
})

test_that("coloc: blocks that were not updated, or have nothing finemapped, are skipped", {
  paths <- local_block()
  write_index(finemapped_fixture_rows(), "finemapped")
  vroom::vroom_write(
    read_tsv(pipeline_metadata_file_paths()$updated_ld_blocks)[0, ],
    pipeline_metadata_file_paths()$updated_ld_blocks
  )
  result <- run_coloc(paths)
  expect_step_succeeded(result, paths$coloc_complete)
  expect_true(any(grepl("Nothing to coloc", result$output)))
  expect_false(file.exists(paths$coloc_pairwise))

  paths <- local_block()
  result <- run_coloc(paths)
  expect_step_succeeded(result, paths$coloc_complete)
  expect_false(file.exists(paths$coloc_pairwise))
})

worker_guid <- "upload_2"
compare_guid <- "upload_1"

upload_id <- function(guid) {
  return(paste0(guid, "_", fixture_block, "_1"))
}

as_upload <- function(rows, guid) {
  return(dplyr::mutate(rows, study = guid, unique_study_id = upload_id(guid)))
}

#' The worker's signal is study_a's 2nd signal, >50kb from everything else. The compare upload's signal is study_a's
#' 1st signal, which study_b colocalises with and study_c sits next to
worker_fixture_rows <- function() {
  fixture <- finemapped_fixture_rows()
  return(list(
    worker = as_upload(dplyr::filter(fixture, unique_study_id == unique_id("study_a", 2)), worker_guid),
    compare = as_upload(dplyr::filter(fixture, unique_study_id == unique_id("study_a", 1)), compare_guid),
    existing = dplyr::filter(fixture, study %in% c("study_b", "study_c"))
  ))
}

#' Lays out a worker run: the worker's and the compare upload's finemapped studies under gwas_upload/, the existing
#' studies in the main pipeline block, and the worker's updated LD blocks file
local_worker_block <- function(worker_min_p = NULL) {
  main_paths <- local_block()
  rows <- worker_fixture_rows()
  if (!is.null(worker_min_p)) rows$worker$min_p <- worker_min_p
  vroom::vroom_write(rows$existing, main_paths$finemapped_studies)

  worker_paths <- gwas_upload_ld_block_file_paths(worker_guid, fixture_block)
  compare_paths <- gwas_upload_ld_block_file_paths(compare_guid, fixture_block)
  for (upload_paths in list(worker_paths, compare_paths)) {
    dir.create(upload_paths$ld_block_data, recursive = TRUE, showWarnings = FALSE)
  }
  vroom::vroom_write(rows$worker, worker_paths$finemapped_studies)
  vroom::vroom_write(rows$compare, compare_paths$finemapped_studies)

  # Same string the worker builds in update_directories_for_worker, as the coloc step matches data_dir exactly
  worker_metadata_dir <- glue::glue("{gwas_upload_dir}pipeline_metadata/gwas_upload/{worker_guid}/")
  dir.create(worker_metadata_dir, recursive = TRUE, showWarnings = FALSE)
  worker_ld_block_data_dir <- glue::glue("{gwas_upload_dir}ld_blocks/gwas_upload/{worker_guid}/")
  updated_ld_blocks <- read_tsv(pipeline_metadata_file_paths()$updated_ld_blocks) |>
    dplyr::mutate(data_dir = paste0(worker_ld_block_data_dir, ld_block))
  vroom::vroom_write(
    updated_ld_blocks,
    file.path(worker_metadata_dir, basename(pipeline_metadata_file_paths()$updated_ld_blocks))
  )
  return(list(worker = worker_paths, compare = compare_paths))
}

run_worker_coloc <- function(paths) {
  return(run_coloc(
    paths$worker,
    "--worker_guid", worker_guid,
    "--worker_p_value_threshold", lowest_p_value_threshold,
    "--gwas_upload_ids_to_compare", compare_guid
  ))
}

test_that("coloc (worker): existing studies near a compare upload's signal are compared, even far from the worker", {
  paths <- local_worker_block()

  result <- run_worker_coloc(paths)
  expect_step_succeeded(result, paths$worker$coloc_complete)

  # Only pairs with an upload in them: the worker is too far from anything, study_b x study_c involves no upload
  coloc_results <- read_coloc(paths$worker)
  expect_equal(nrow(coloc_results), 2)
  expect_gt(find_pair(coloc_results, upload_id(compare_guid), unique_id("study_b"))$h4, 0.8)
  expect_lt(find_pair(coloc_results, upload_id(compare_guid), unique_id("study_c"))$h4, 0.2)

  worker_finemapped <- read_tsv(paths$worker$finemapped_studies, col_types = finemapped_column_types)
  expect_setequal(worker_finemapped$study, c(worker_guid, compare_guid, "study_b", "study_c"))
})

test_that("coloc (worker): blocks where the worker has no signal skip the compare uploads", {
  paths <- local_worker_block(worker_min_p = 0.01)

  result <- run_worker_coloc(paths)
  expect_step_succeeded(result, paths$worker$coloc_complete)
  expect_true(any(grepl("Nothing to coloc", result$output)))
  expect_false(file.exists(paths$worker$coloc_pairwise))
})

test_that("coloc (worker): a compare upload's own pairs are reused, and only for studies loaded in this run", {
  paths <- local_worker_block()
  compare_own_pairs <- data.frame(
    unique_study_a = c(unique_id("study_b"), unique_id("study_gone")),
    study_a = c("study_b", "study_gone"),
    unique_study_b = upload_id(compare_guid),
    study_b = compare_guid,
    bp_distance = 0, ignore = FALSE, false_positive = FALSE, false_negative = FALSE,
    nsnps = 1254, h4 = 0.123, PP.H4.abf = 0.123, ld_block = fixture_block
  )
  vroom::vroom_write(compare_own_pairs, paths$compare$coloc_pairwise)

  result <- run_worker_coloc(paths)
  expect_step_succeeded(result, paths$worker$coloc_complete)
  expect_true(any(grepl(glue::glue("Reused 1 coloc pairs from compare upload {compare_guid}"), result$output)))
  expect_true(any(grepl("Found 1 study pairs to coloc", result$output)))

  coloc_results <- read_coloc(paths$worker)
  expect_equal(nrow(coloc_results), 2)
  expect_equal(find_pair(coloc_results, upload_id(compare_guid), unique_id("study_b"))$h4, 0.123)
  expect_lt(find_pair(coloc_results, upload_id(compare_guid), unique_id("study_c"))$h4, 0.2)
  expect_false(any(coloc_results$study_a == "study_gone" | coloc_results$study_b == "study_gone", na.rm = TRUE))
})
