source("constants.R")
source("common_extraction_functions.R")

parser <- argparser::arg_parser("Extract regions from an analysis in an OpenGWAS Store Release (ogquery)")
parser <- argparser::add_argument(
  parser,
  "--extracted_study_location",
  help = "Study extraction directory",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--extracted_output_file",
  help = "Extracted output file",
  type = "character"
)

args <- argparser::parse_args(parser)

main <- function() {
  study <- vroom::vroom(pipeline_metadata_file_paths()$studies_to_process, show_col_types = F) |>
    dplyr::filter(extracted_location == args$extracted_study_location)
  if (nrow(study) != 1) stop("Error: cant find study to process")

  # study_location is {release_location}#{analysis_id}, see calculate_ogquery_studies_to_process()
  release_location <- sub("#[^#]*$", "", study$study_location)
  analysis_id <- sub("^.*#", "", study$study_location)

  extracted_study_dir <<- args$extracted_study_location
  dir.create(glue::glue("{extracted_study_dir}/gwas"), showWarnings = F, recursive = T)
  dir.create(glue::glue("{extracted_study_dir}/extracted"), showWarnings = F, recursive = T)
  dir.create(glue::glue("{extracted_study_dir}/standardised"), showWarnings = F, recursive = T)
  dir.create(glue::glue("{extracted_study_dir}/imputed"), showWarnings = F, recursive = T)
  dir.create(glue::glue("{extracted_study_dir}/finemapped"), showWarnings = F, recursive = T)
  dir.create(glue::glue("{extracted_study_dir}/svgs"), showWarnings = F, recursive = T)

  # Only the analysis's observed associations are read: GP map imputes for itself. The whole GWAS is only kept until
  # its regions are extracted, uncompressed as gzip would take longer than the rest of the read
  gwas_file <- glue::glue("{extracted_study_dir}/gwas/ogquery_analysis.tsv")
  on.exit(unlink(c(gwas_file, paste0(gwas_file, ".tmp"))), add = TRUE)
  output <- system2(
    ogquery_python,
    c("read_ogquery_analysis.py", "--release", release_location, "--analysis", analysis_id, "--out", gwas_file),
    stdout = TRUE,
    stderr = TRUE
  )
  if (!is.null(attr(output, "status")) && attr(output, "status") != 0) {
    stop(glue::glue("Error: could not read {analysis_id} from {release_location}:\n{paste(output, collapse = '\n')}"))
  }
  message(paste(output, collapse = "\n"))

  study_metadata <- build_study_metadata_from_studies_to_process(study)
  study_metadata$file_location <- gwas_file
  study_metadata$file_type <- extraction_file_types$csv
  study_metadata$extracted_location <- extracted_study_dir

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
    args$extracted_output_file,
    create_full_svgs = TRUE,
    extract_all_blocks = isTRUE(as.logical(study_metadata$extract_all_ld_blocks))
  )
  return(invisible(NULL))
}

invisible(main())
