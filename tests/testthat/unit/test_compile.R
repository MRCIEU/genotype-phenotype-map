# "rare-partner" is a rare study that shares the trait of the common study "trait-owner", as the ukb-wes-* studies do
# with ukb-b-* / ukb-d-*. "other" and "unused" are common studies with traits of their own
common_studies <- c("trait-owner", "other", "unused")

#' Writes the LD block files and the processed studies and traits of the last release, as compile_results.R reads them
write_compile_inputs <- function(paths) {
  all_studies <- c(common_studies, "rare-partner")
  for (form in c("extracted", "standardised", "imputed")) {
    write_index(study_index_row(all_studies, paste0(all_studies, ".tsv.gz")), form)
  }

  finemapped <- lapply(common_studies, function(study_name) {
    return(dplyr::mutate(
      finemapped_fixture_rows("study_b"),
      study = study_name,
      unique_study_id = paste0(study_name, "_", fixture_block, "_1")
    ))
  }) |> dplyr::bind_rows()
  write_index(finemapped, "finemapped")

  vroom::vroom_write(
    data.frame(study_a = "other", study_b = "trait-owner", ld_block = fixture_block, PP.H3.abf = 0, PP.H4.abf = 0.9),
    paths$coloc_pairwise
  )
  vroom::vroom_write(
    data.frame(unique_study_id = finemapped$unique_study_id[1:2], component = 1, ld_block = fixture_block),
    paths$clustered
  )
  vroom::vroom_write(
    data.frame(
      traits = "rare-partner_EUR_1_1000000-A-G, rare-partner_EUR_1_1000001-A-G", candidate_snp = "1:1000000_A_G",
      min_ps = "1e-10, 1e-9", genes = "NA, NA", ld_block = fixture_block, files = "a.tsv.gz, b.tsv.gz"
    ),
    paths$compare_rare_results
  )

  studies <- lapply(all_studies, function(study_name) {
    return(studies_to_process_row(study_name, data_formats$tsv, "unit"))
  }) |> dplyr::bind_rows()
  studies$trait[studies$study_name == "rare-partner"] <- "trait-owner"
  studies$variant_type[studies$study_name == "rare-partner"] <- variant_types$rare_exome
  vroom::vroom_write(studies, file.path(pipeline_metadata_dir, "last_studies_processed.tsv.gz"))
  write_studies_to_process(dplyr::filter(studies, study_name == "other"))

  vroom::vroom_write(
    data.frame(
      data_type = data_types$phenotype, study_name = common_studies, trait = common_studies,
      category = "Unit", score = 5
    ),
    file.path(pipeline_metadata_dir, "last_traits_processed.tsv.gz")
  )
  return(invisible(NULL))
}

#' Runs compile_results.R and returns its new studies_processed, traits_processed, coloc pairs and rare results
run_compile <- function(...) {
  out_dir <- file.path(results_dir, "compile")
  unlink(out_dir, recursive = TRUE)
  dir.create(out_dir, recursive = TRUE)
  studies_file <- file.path(out_dir, "studies_processed.tsv.gz")
  traits_file <- file.path(out_dir, "traits_processed.tsv.gz")
  pairwise_file <- file.path(out_dir, "coloc_pairwise_results.tsv.gz")
  rare_file <- file.path(out_dir, "rare_results.tsv.gz")

  result <- run_step(
    "compile_results.R",
    "--studies_to_process", pipeline_metadata_file_paths()$studies_to_process,
    "--studies_processed", file.path(pipeline_metadata_dir, "last_studies_processed.tsv.gz"),
    "--traits_processed", file.path(pipeline_metadata_dir, "last_traits_processed.tsv.gz"),
    "--new_studies_processed_file", studies_file,
    "--new_traits_processed_file", traits_file,
    "--study_extractions_file", file.path(out_dir, "study_extractions.tsv.gz"),
    "--coloc_pairwise_results_file", pairwise_file,
    "--coloc_clustered_results_file", file.path(out_dir, "coloc_clustered_results.tsv.gz"),
    "--rare_results_file", rare_file,
    ...
  )
  # coloc_pairwise_results is the last file written
  expect_step_succeeded(result, pairwise_file)
  return(list(
    studies = read_tsv(studies_file),
    traits = read_tsv(traits_file),
    pairwise = read_tsv(pairwise_file, delim = "\t"),
    rare = read_tsv(rare_file, delim = "\t")
  ))
}

test_that("compile: a blocked study's trait is kept while a rare study still uses it", {
  local_block()
  # default_block_list.csv keeps the unsuffixed clustered file name
  block_list_file <- file.path(pipeline_metadata_dir, "default_block_list.csv")
  vroom::vroom_write(
    data.frame(id_pattern = c("^trait-owner$", "^unused$"), cis_trans = NA), block_list_file,
    delim = ","
  )
  write_compile_inputs(ld_block_file_paths(fixture_block, block_list = block_list_file))

  compiled <- run_compile("--block_list", block_list_file)
  expect_setequal(compiled$studies$study_name, c("other", "rare-partner"))
  # create_db needs a trait for every study: studies.trait_id is NOT NULL
  expect_setequal(compiled$traits$study_name, c("other", "trait-owner"))
  # the only pair is with trait-owner, which leaves a file with just the header
  expect_equal(nrow(compiled$pairwise), 0)
  expect_equal(names(compiled$pairwise), c("study_a", "study_b", "ld_block", "PP.H3.abf", "PP.H4.abf"))
  expect_equal(nrow(compiled$rare), 1)
})

test_that("compile: the rare results of a blocked study are left out, and the pairs of the other studies kept", {
  local_block()
  block_list_file <- file.path(pipeline_metadata_dir, "default_block_list.csv")
  vroom::vroom_write(
    data.frame(id_pattern = c("^rare-partner$", "unus*"), cis_trans = NA), block_list_file,
    delim = ","
  )
  write_compile_inputs(ld_block_file_paths(fixture_block, block_list = block_list_file))

  compiled <- run_compile("--block_list", block_list_file)
  expect_setequal(compiled$studies$study_name, c("other", "trait-owner"))
  expect_equal(nrow(compiled$rare), 0)
  expect_equal(compiled$pairwise$study_a, "other")
  expect_equal(compiled$pairwise$study_b, "trait-owner")
})

test_that("compile: --allow_list keeps the trait of a released rare study when its owner isn't released", {
  local_block()
  allow_list_file <- file.path(pipeline_metadata_dir, "unit_allow_list.csv")
  vroom::vroom_write(data.frame(id_pattern = "^rare-partner$", cis_trans = NA), allow_list_file, delim = ",")
  write_compile_inputs(ld_block_file_paths(fixture_block))

  compiled <- run_compile("--allow_list", allow_list_file)
  expect_equal(compiled$studies$study_name, "rare-partner")
  expect_equal(compiled$traits$study_name, "trait-owner")
})
