# One-shot generator for the finemapped studies that the worker test colocalises its upload with.
#
# Run once, inside the apptainer image, from the repo root:
#   Rscript tests/generate_worker_fixture.R
#
# It copies the main pipeline's studies near the test upload's signal out of the production data, so that a pipeline
# run can't change the worker test's results. Rerun it only to refresh that copy, e.g. if the finemapped file format
# changes: the test then runs against the new studies. It is not run as part of the test suite.

source("pipeline_steps/constants.R")

project_dir <- "/local-scratch/projects/genotype-phenotype-map"
e2e_data_dir <- file.path(project_dir, "test/e2e/data")
fixture_dir <- file.path(e2e_data_dir, "input_studies/worker_existing_studies")

ld_block <- "EUR/1/101384499-103762931"
compare_guid <- "22d5cdd8-ac0b-bb58-d2c3-c342ac8ec78b"
# Wider than the coloc step's bp_range, so the upload's lead SNP can move without needing a new copy
max_distance <- 250000

main <- function() {
  # The compare upload is the same GWAS as the upload under test, and is a permanent part of the test data
  upload_bp <- vroom::vroom(
    file.path(
      e2e_data_dir, "gwas_upload_test_setup/ld_blocks/gwas_upload", compare_guid, ld_block, "finemapped_studies.tsv"
    ),
    col_types = finemapped_column_types,
    show_col_types = FALSE
  ) |>
    dplyr::filter(study == compare_guid) |>
    dplyr::pull(bp)
  stopifnot(length(upload_bp) == 1)

  existing_studies <- vroom::vroom(
    file.path(project_dir, "data/ld_blocks", ld_block, "finemapped_studies.tsv"),
    col_types = finemapped_column_types,
    show_col_types = FALSE
  ) |>
    dplyr::filter(min_p <= min_p_allowed_for_worker & abs(bp - upload_bp) <= max_distance)
  stopifnot(nrow(existing_studies) > 0, all(file.exists(existing_studies$file)))

  # The worker only reads `file`, so the other two are blanked rather than left pointing at production
  frozen_studies <- existing_studies |>
    dplyr::mutate(
      file = file.path(fixture_dir, "study", study, "finemapped", basename(file)),
      file_with_lbfs = NA,
      svg_file = NA
    )

  unlink(fixture_dir, recursive = TRUE)
  for (study_dir in unique(dirname(frozen_studies$file))) {
    dir.create(study_dir, recursive = TRUE)
  }
  copied <- file.copy(existing_studies$file, frozen_studies$file)
  stopifnot(all(copied))
  vroom::vroom_write(frozen_studies, file.path(fixture_dir, "finemapped_studies.tsv"))

  message("Copied ", nrow(frozen_studies), " finemapped studies to ", fixture_dir)
  return(invisible(NULL))
}

main()
