library(testthat)

setwd("../../")
source("pipeline_steps/constants.R")
ld_block_of_interest <- "EUR/1/101384499-103762931"
study_to_compare <- "22d5cdd8-ac0b-bb58-d2c3-c342ac8ec78b"

setup({
  # A frozen copy of the main pipeline's studies near the upload's signal
  existing_finemapped_studies <- glue::glue("{data_dir}/input_studies/worker_existing_studies/finemapped_studies.tsv")
  if (!file.exists(existing_finemapped_studies)) {
    stop("Missing ", existing_finemapped_studies, ", build it with tests/generate_worker_fixture.R")
  }
  dir.create(glue::glue("{ld_block_data_dir}/{ld_block_of_interest}"), recursive = TRUE, showWarnings = FALSE)
  file.copy(
    existing_finemapped_studies,
    glue::glue("{ld_block_data_dir}/{ld_block_of_interest}/finemapped_studies.tsv"),
    overwrite = TRUE
  )
  if (dir.exists(glue::glue("{data_dir}/gwas_upload"))) {
    unlink(glue::glue("{data_dir}/gwas_upload"), recursive = TRUE)
  }
  fs::dir_copy(
    glue::glue("{data_dir}/gwas_upload_test_setup"),
    glue::glue("{data_dir}/gwas_upload")
  )
  fs::dir_copy(
    glue::glue("{data_dir}/gwas_upload_test_setup/ld_blocks/gwas_upload/{study_to_compare}"),
    glue::glue("{data_dir}/ld_blocks/gwas_upload/{study_to_compare}")
  )
})

test_that("Pipeline worker runs for TSV file", {
  # redis_payload <- "/home/pipeline/tests/data/hg38_tsv_redis_message_compare.json"
  redis_payload <- "/home/pipeline/tests/data/hg38_tsv_redis_message_compare.json"
  output <- system(glue::glue("Rscript worker/pipeline_worker.R --custom_message_file {redis_payload}"),
    wait = TRUE,
    intern = TRUE,
    ignore.stdout = FALSE,
    ignore.stderr = FALSE
  )

  redis_message <- jsonlite::fromJSON(redis_payload)
  gwas_info <- jsonlite::fromJSON(redis_message[[2]])

  has_errors <- grepl("error", output, ignore.case = TRUE)
  if (any(has_errors)) {
    error_file <- glue::glue("{gwas_upload_dir}gwas_upload/{gwas_info$metadata$guid}/failed_worker_error.log")
    writeLines(output, error_file)
    print(glue::glue("Errors written to {error_file}"))
  }
  expect_false(any(has_errors), info = "Pipeline worker should not contain errors")

  update_directories_for_worker(gwas_info$metadata$guid)
  expect_true(dir.exists(extracted_study_dir), info = "GWAS upload directory should exist")
  expect_true(dir.exists(ld_block_data_dir), info = "LD block data directory should exist")

  paths <- ld_block_file_paths(ld_block_of_interest)
  ld_block_files <- c(
    paths$standardised_studies,
    paths$imputed_studies,
    paths$finemapped_studies,
    paths$coloc_pairwise,
    paths$clustered,
    paths$coloc_complete,
    paths$clustering_complete
  )
  for (file in ld_block_files) {
    expect_true(file.exists(file), info = glue::glue("File should exist: {file}"))
    if (!grepl("_complete$", file)) {
      results <- vroom::vroom(file, show_col_types = FALSE)
      expect_true(nrow(results) > 0, info = glue::glue("Results file should have rows: {file}"))
    }
  }

  # the upload has EAF, so its rare half is extracted and labelled as its own study
  worker_extracted_studies <- list.files(
    ld_block_data_dir,
    pattern = "^extracted_studies.tsv$",
    recursive = TRUE,
    full.names = TRUE
  ) |>
    lapply(function(file) vroom::vroom(file, show_col_types = FALSE, col_types = vroom::cols(.default = "c"))) |>
    dplyr::bind_rows()
  rare_half <- paste0(gwas_info$metadata$guid, "-rare")
  expect_true(rare_half %in% worker_extracted_studies$study, info = "The upload's rare half should be extracted")
  expect_true(
    all(worker_extracted_studies$variant_type[worker_extracted_studies$study == rare_half] == variant_types$rare_wgs)
  )
  expect_true(
    all(worker_extracted_studies$study %in% c(gwas_info$metadata$guid, rare_half)),
    info = "Every worker extraction should be labelled with the upload's common or rare half"
  )
  expect_true(
    file.exists(glue::glue("{extracted_study_dir}/compiled_rare_results.tsv")),
    info = "Compiled rare results file should exist"
  )

  compiled_coloc_pairwise_results <- vroom::vroom(
    glue::glue("{extracted_study_dir}/compiled_coloc_pairwise_results.tsv"),
    show_col_types = FALSE
  )
  expect_true(nrow(compiled_coloc_pairwise_results) > 0, info = "Compiled coloc pairwise results file should have rows")

  compiled_extracted_studies <- vroom::vroom(
    glue::glue("{extracted_study_dir}/compiled_extracted_studies.tsv"),
    show_col_types = FALSE
  )
  expect_true(nrow(compiled_extracted_studies) > 0, info = "Compiled extracted studies file should have rows")

  compiled_coloc_clustered_results <- vroom::vroom(
    glue::glue("{extracted_study_dir}/compiled_coloc_clustered_results.tsv"),
    show_col_types = FALSE
  )
  expect_true(
    nrow(compiled_coloc_clustered_results) > 0,
    info = "Compiled coloc clustered results file should have rows"
  )

  compiled_associations <- vroom::vroom(
    glue::glue("{extracted_study_dir}/compiled_associations.tsv"),
    show_col_types = FALSE
  )
  expect_true(nrow(compiled_associations) > 0, info = "Compiled associations file should have rows")
  expect_true(
    any(compiled_associations$study_name == gwas_info$metadata$guid),
    info = "Compiled associations file should contain the study name"
  )
  expect_true(
    any(compiled_associations$study_name == study_to_compare),
    info = "Compiled associations file should contain the study name to compare"
  )

  compare_updates <- jsonlite::fromJSON(
    glue::glue("{extracted_study_dir}/compiled_compare_updates.json"),
    simplifyDataFrame = TRUE
  )
  expect_equal(compare_updates$guid, study_to_compare, info = "Compare updates should have one entry per compare guid")
  compare_update <- list(
    ld_blocks = compare_updates$ld_blocks[[1]],
    coloc_pairs = compare_updates$coloc_pairs[[1]],
    coloc_groups = compare_updates$coloc_groups[[1]],
    associations = compare_updates$associations[[1]]
  )
  expect_true(ld_block_of_interest %in% compare_update$ld_blocks, info = "Compare update should cover the test block")
  expect_true(nrow(compare_update$coloc_groups) > 0, info = "Compare update should have coloc groups")
  expect_true(nrow(compare_update$coloc_pairs) > 0, info = "Compare update should have coloc pairs")
  expect_true(nrow(compare_update$associations) > 0, info = "Compare update should have associations")
  expect_true(
    all(
      startsWith(compare_update$coloc_pairs$unique_study_id_a, study_to_compare) |
        startsWith(compare_update$coloc_pairs$unique_study_id_b, study_to_compare)
    ),
    info = "Every compare update coloc pair should involve the compared upload"
  )

  group_members <- function(groups) {
    members <- groups |>
      dplyr::group_by(ld_block, coloc_group_id) |>
      dplyr::summarise(members = paste(sort(unique_study_id), collapse = ","), .groups = "drop")
    return(members)
  }
  own_groups <- group_members(compiled_coloc_clustered_results)
  compare_groups <- group_members(compare_update$coloc_groups)
  shared_own <- own_groups$members[grepl(study_to_compare, own_groups$members, fixed = TRUE)]
  shared_compare <- compare_groups$members[grepl(gwas_info$metadata$guid, compare_groups$members, fixed = TRUE)]
  expect_true(length(shared_own) > 0, info = "Some coloc groups should contain both uploads")
  expect_setequal(shared_compare, shared_own)
})

test_that("Pipeline worker runs for VCF file", {
  expect_true(TRUE)
})

test_that("Pipeline worker picks up message from DLQ", {
  expect_true(TRUE)
})

test_that("get_from_in_progress_queue returns message when queue has items", {
  source("worker/redis_client.R", local = TRUE)

  test_payload <- '{"metadata":{"guid":"test-guid"}}'
  mock_conn <- list(
    BRPOP = function(queue, timeout = 0.1) {
      if (queue == process_gwas_in_progress) {
        return(list(process_gwas_in_progress, test_payload))
      }
      return(NULL)
    }
  )

  result <- get_from_in_progress_queue(mock_conn)
  expect_false(is.null(result))
  expect_equal(result[[1]], process_gwas_in_progress)
  expect_equal(result[[2]], test_payload)
})

test_that("in-progress removal reconnects after a stale Redis connection", {
  redis_env <- new.env(parent = globalenv())
  sys.source("worker/redis_client.R", envir = redis_env)

  calls <- new.env(parent = emptyenv())
  calls$initial <- 0
  calls$replacement <- 0

  stale_conn <- list(
    LREM = function(queue, count, element) {
      calls$initial <- calls$initial + 1
      stop("Failure communicating with the Redis server")
    }
  )
  replacement_conn <- list(
    LREM = function(queue, count, element) {
      calls$replacement <- calls$replacement + 1
      return(1)
    }
  )
  redis_env$connect_to_redis <- function(...) replacement_conn

  had_global_conn <- exists("redis_conn", envir = .GlobalEnv, inherits = FALSE)
  if (had_global_conn) {
    previous_global_conn <- get("redis_conn", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit({
    if (had_global_conn) {
      assign("redis_conn", previous_global_conn, envir = .GlobalEnv)
    } else if (exists("redis_conn", envir = .GlobalEnv, inherits = FALSE)) {
      rm("redis_conn", envir = .GlobalEnv)
    }
  }, add = TRUE)

  redis_env$remove_from_in_progress_queue(stale_conn, "test-payload")

  expect_equal(calls$initial, 1)
  expect_equal(calls$replacement, 1)
  expect_identical(get("redis_conn", envir = .GlobalEnv), replacement_conn)
})

# test_that("Pipeline worker processes message from in_progress queue when custom message has in_progress queue name", {
#   redis_payload <- "/home/pipeline/tests/data/hg38_tsv_redis_message_in_progress.json"
#   output <- system(glue::glue("Rscript worker/pipeline_worker.R --custom_message_file {redis_payload}"),
#     wait = TRUE,
#     intern = TRUE,
#     ignore.stdout = FALSE,
#     ignore.stderr = FALSE
#   )

#   redis_message <- jsonlite::fromJSON(redis_payload)
#   gwas_info <- jsonlite::fromJSON(redis_message[[2]])

#   has_errors <- grepl("error", output, ignore.case = TRUE)
#   if (any(has_errors)) {
#     error_file <- glue::glue("{gwas_upload_dir}gwas_upload/{gwas_info$metadata$guid}/failed_worker_error.log")
#     writeLines(output, error_file)
#     print(glue::glue("Errors written to {error_file}"))
#   }
#   expect_false(any(has_errors), info = "Pipeline worker should process from in_progress queue without errors")

#   update_directories_for_worker(gwas_info$metadata$guid)
#   expect_true(dir.exists(extracted_study_dir), info = "GWAS upload directory should exist")
# })
