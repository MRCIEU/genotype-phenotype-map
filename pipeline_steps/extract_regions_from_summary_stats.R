source("constants.R")
source("common_extraction_functions.R")

parser <- argparser::arg_parser("Extract regions from a delimited file (csv, tsv)")
parser <- argparser::add_argument(
  parser,
  "--worker_guid",
  help = "Worker GUID (worker pipeline path)",
  type = "character",
  default = NA
)
parser <- argparser::add_argument(
  parser,
  "--extracted_study_location",
  help = "Study extraction directory (main pipeline path)",
  type = "character",
  default = NA
)
parser <- argparser::add_argument(
  parser,
  "--extracted_output_file",
  help = "Extracted output file (main pipeline path)",
  type = "character",
  default = NA
)
parser <- argparser::add_argument(
  parser,
  "--rare_half",
  help = "Worker only: extract the upload's rare half, described by rare/study_metadata.json",
  flag = TRUE
)

args <- argparser::parse_args(parser)
is_worker <- !is.na(args$worker_guid)

main <- function() {
  if (is_worker) {
    update_directories_for_worker(args$worker_guid)
    if (args$rare_half) {
      extracted_study_dir <<- glue::glue("{extracted_study_dir}rare/")
    }
    study_metadata <- jsonlite::fromJSON(glue::glue("{extracted_study_dir}/study_metadata.json"))
    if (is.null(study_metadata$study_name) || is.na(study_metadata$study_name)) {
      study_metadata$study_name <- ifelse(
        !is.null(study_metadata$name) && !is.na(study_metadata$name),
        study_metadata$name,
        study_metadata$guid
      )
    }
    extracted_output_file <- glue::glue("{extracted_study_dir}/extracted_snps.tsv")
  } else {
    if (is.na(args$extracted_study_location) || is.na(args$extracted_output_file)) {
      stop(paste(
        "Error: either --worker_guid or both --extracted_study_location and",
        "--extracted_output_file are required"
      ))
    }

    study <- vroom::vroom(pipeline_metadata_file_paths()$studies_to_process, show_col_types = F) |>
      dplyr::filter(extracted_location == args$extracted_study_location)
    if (nrow(study) != 1) stop("Error: cant find study to process")

    extracted_study_dir <<- args$extracted_study_location
    study_metadata <- build_study_metadata_from_studies_to_process(study)
    extracted_output_file <- args$extracted_output_file
  }

  dir.create(glue::glue("{extracted_study_dir}/gwas"), showWarnings = F, recursive = T)
  dir.create(glue::glue("{extracted_study_dir}/extracted"), showWarnings = F, recursive = T)
  dir.create(glue::glue("{extracted_study_dir}/standardised"), showWarnings = F, recursive = T)
  dir.create(glue::glue("{extracted_study_dir}/imputed"), showWarnings = F, recursive = T)
  dir.create(glue::glue("{extracted_study_dir}/finemapped"), showWarnings = F, recursive = T)
  # Full-trait SVGs are main-pipeline only (worker uses finemap/upload UI paths instead)
  if (!is_worker) {
    dir.create(glue::glue("{extracted_study_dir}/svgs"), showWarnings = F, recursive = T)
    study_metadata$extracted_location <- extracted_study_dir
  }

  p_value_threshold <- ifelse(
    is.na(study_metadata$p_value_threshold) || is.null(study_metadata$p_value_threshold),
    lowest_p_value_threshold,
    as.numeric(study_metadata$p_value_threshold)
  )

  ld_blocks <- vroom::vroom("data/ld_blocks.tsv", show_col_types = F) |>
    dplyr::filter(ancestry == study_metadata$ancestry)

  extract_summary_stats_regions(
    study_metadata,
    ld_blocks,
    p_value_threshold,
    extracted_output_file,
    create_full_svgs = !is_worker,
    extract_all_blocks = !is_worker && isTRUE(as.logical(study_metadata$extract_all_ld_blocks))
  )
  return(invisible(NULL))
}

invisible(main())
