# identify_studies_to_process.R reads tests/data/study_list.csv when TEST_RUN is set, and runs from the repo root
run_identify <- function() {
  output <- withr::with_dir(
    repo_root,
    suppressWarnings(system2(
      "Rscript",
      "pipeline_steps/identify_studies_to_process.R",
      stdout = TRUE,
      stderr = TRUE
    ))
  )
  status <- attr(output, "status")
  if (is.null(status)) status <- 0
  return(list(status = status, output = output))
}

test_that("identify: a summary_stats GWAS with a rare_variant_type is split into {name} and {name}-rare", {
  local_block()
  result <- run_identify()
  expect_step_succeeded(result, pipeline_metadata_file_paths()$studies_to_process)

  studies_to_process <- read_tsv(pipeline_metadata_file_paths()$studies_to_process)
  common <- dplyr::filter(studies_to_process, study_name == "test-height")
  rare <- dplyr::filter(studies_to_process, study_name == "test-height-rare")
  expect_equal(nrow(common), 1)
  expect_equal(nrow(rare), 1)

  expect_equal(common$trait, "test-height")
  expect_equal(common$variant_type, variant_types$common)
  expect_equal(rare$trait, "test-height")
  expect_equal(rare$variant_type, variant_types$rare_wgs)
  expect_equal(rare$extracted_location, paste0(data_dir, "study/test-height-rare/"))
  expect_equal(common$extracted_location, paste0(data_dir, "study/test-height/"))
  expect_false(rare$extract_all_ld_blocks)
  expect_equal(rare$study_location, common$study_location)
  expect_equal(rare$trait_name, common$trait_name)

  # only the summary_stats row sets rare_variant_type, so no other study is split
  expect_equal(sum(endsWith(studies_to_process$study_name, "-rare")), 1)
})
