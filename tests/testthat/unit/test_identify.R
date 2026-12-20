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

# The ogquery tests call calculate_ogquery_studies_to_process() directly: an ogquery row in tests/data/study_list.csv
# would also be run by the e2e pipeline test. Only the script's function definitions are loaded, not its top level code.
identify_functions <- new.env()
for (expression in parse(file.path(pipeline_steps_dir, "identify_studies_to_process.R"))) {
  is_function_definition <- is.call(expression) && identical(expression[[1]], as.name("<-")) &&
    is.call(expression[[3]]) && identical(expression[[3]][[1]], as.name("function"))
  if (is_function_definition) eval(expression, envir = identify_functions)
}

ogquery_test_release <- file.path(repo_root, "tests/data/ogquery/hybrid_observed")

ogquery_entry <- function(data_location, reference_build = reference_builds$GRCh38, rare_variant_type = "rare_wgs") {
  return(data.frame(
    id_pattern = "*", data_type = data_types$phenotype, source = "manual", data_format = data_formats$ogquery,
    bespoke_parsing = "none", data_location = data_location, ancestry = "EUR", reference_build = reference_build,
    p_value_threshold = 1.5e-4, variant_type = variant_types$common, metadata_type = metadata_types$csv,
    coverage = coverage_types$dense, processing_complete = FALSE, extract_all_ld_blocks = TRUE,
    rare_variant_type = rare_variant_type
  ))
}

write_ogquery_metadata <- function(release_location = ogquery_test_release, analysis_ids = c("trait_a", "trait_b")) {
  data_location <- withr::local_tempdir(.local_envir = parent.frame())
  metadata <- data.frame(
    study_name = paste0("test_", analysis_ids), release_location = release_location, analysis_id = analysis_ids,
    trait = paste("Trait", analysis_ids), sample_size = 1000, category = "Continuous", source = "test_store",
    name = "Test store", url = NA, doi = NA
  )
  vroom::vroom_write(metadata, file.path(data_location, "metadata.csv"), delim = ",")
  return(data_location)
}

calculate_ogquery <- function(entry) {
  return(identify_functions$calculate_ogquery_studies_to_process(entry))
}

test_that("identify: each analysis in an ogquery metadata.csv is a study, split into {name} and {name}-rare", {
  studies <- calculate_ogquery(ogquery_entry(write_ogquery_metadata()))

  expect_equal(studies$study_name, c("test-trait-a", "test-trait-b", "test-trait-a-rare", "test-trait-b-rare"))
  expect_equal(studies$trait, c("test-trait-a", "test-trait-b", "test-trait-a", "test-trait-b"))
  expect_equal(unique(studies$data_format), data_formats$ogquery)
  expect_equal(studies$study_location[1], paste0(ogquery_test_release, "#trait_a"))
  expect_equal(studies$study_location[3], studies$study_location[1])
  expect_equal(studies$source[1], "test-store")
  expect_equal(studies$category[1], study_categories$continuous)
  expect_equal(studies$variant_type, rep(c(variant_types$common, variant_types$rare_wgs), each = 2))
  expect_equal(studies$extracted_location[3], paste0(data_dir, "study/test-trait-a-rare/"))
  expect_equal(studies$extract_all_ld_blocks, c(TRUE, TRUE, FALSE, FALSE))
})

test_that("identify: a relative release_location is read from the metadata.csv folder", {
  data_location <- write_ogquery_metadata(release_location = "hybrid_observed", analysis_ids = "trait_a")
  file.symlink(ogquery_test_release, file.path(data_location, "hybrid_observed"))
  studies <- calculate_ogquery(ogquery_entry(data_location, rare_variant_type = NA))

  expect_equal(studies$study_name, "test-trait-a")
  expect_equal(studies$study_location, paste0(data_location, "/hybrid_observed#trait_a"))
})

test_that("identify: an ogquery analysis missing from its release, or a release in another build, stops identify", {
  missing_analysis <- ogquery_entry(write_ogquery_metadata(analysis_ids = c("trait_a", "trait_z")))
  expect_error(calculate_ogquery(missing_analysis), "analyses not in .*: trait_z")

  wrong_build <- ogquery_entry(write_ogquery_metadata(), reference_build = reference_builds$GRCh37)
  expect_error(calculate_ogquery(wrong_build), "but its study_list row says GRCh37")

  not_a_release <- ogquery_entry(write_ogquery_metadata(release_location = tempdir()))
  expect_error(calculate_ogquery(not_a_release), "is not an OpenGWAS Store Release")
})

test_that("identify: an ogquery release in an unsupported format stops identify", {
  release <- withr::local_tempdir()
  file.copy(file.path(ogquery_test_release, "analyses.tsv"), release)
  manifest <- jsonlite::fromJSON(file.path(ogquery_test_release, "manifest.json"))
  manifest$format_version <- "0.2.3"
  jsonlite::write_json(manifest, file.path(release, "manifest.json"), auto_unbox = TRUE)

  entry <- ogquery_entry(write_ogquery_metadata(release_location = release))
  expect_error(calculate_ogquery(entry), "format_version 0.2.3")
})
