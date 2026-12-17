source("constants.R")

parser <- argparser::arg_parser("Organise Extracted Regions into LD regions")
parser <- argparser::add_argument(
  parser,
  "--output_file",
  help = "Output file",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--worker_guid",
  help = "Worker GUID",
  type = "character",
  default = NA
)

args <- argparser::parse_args(parser)

main <- function() {
  if (!is.na(args$worker_guid)) {
    update_directories_for_worker(args$worker_guid)
  }
  ld_blocks <- vroom::vroom("data/ld_blocks.tsv", show_col_types = F)
  metadata_paths <- pipeline_metadata_file_paths()
  studies_to_process <- vroom::vroom(metadata_paths$studies_to_process, show_col_types = F)

  extracted_snp_files <- data.frame(
    study_name = studies_to_process$study_name,
    file = as.character(glue::glue("{studies_to_process$extracted_location}extracted_snps.tsv"))
  )
  # filtering out results without any significant SNPs, so we don't hit ulimits on the box
  extracted_snp_files <- dplyr::filter(extracted_snp_files, file.info(file)$size > 70)
  message("Number of extracted snp files: ", nrow(extracted_snp_files))
  # This fails if we try to use vroom
  all_extracted_snps <- lapply(seq_len(nrow(extracted_snp_files)), function(i) {
    extracted_snps <- data.table::fread(extracted_snp_files$file[i])
    # a worker upload has a common and a rare half ({guid}-rare), so each is labelled by its own study
    if (!is.na(args$worker_guid)) {
      extracted_snps$study_name <- extracted_snp_files$study_name[i]
    }
    return(extracted_snps)
  }) |> dplyr::bind_rows()

  # Only full LD block extractions flag blocks below the p value threshold; every other extraction passed it
  if (!"passes_p_value_threshold" %in% names(all_extracted_snps)) {
    all_extracted_snps$passes_p_value_threshold <- TRUE
  }
  all_extracted_snps$passes_p_value_threshold <- dplyr::coalesce(all_extracted_snps$passes_p_value_threshold, TRUE)

  if (is.na(args$worker_guid)) {
    all_extracted_snps$study_name <- stringr::str_extract(all_extracted_snps$file, "(?<=study/).*?(?=/)")
  }
  extracted_snps_by_region <- split(all_extracted_snps, all_extracted_snps$ld_block)

  results <- lapply(extracted_snps_by_region, function(extracted_snps) {
    ld_block <- unique(extracted_snps$ld_block)
    paths <- ld_block_file_paths(ld_block)

    merged_data <- merge(extracted_snps, studies_to_process, by = "study_name")
    if (nrow(extracted_snps) == 0) {
      return()
    }

    extracted_studies <- data.frame(
      study = merged_data$study_name,
      file = merged_data$file,
      ancestry = merged_data$ancestry,
      chr = merged_data$chr,
      bp = merged_data$bp,
      p_value_threshold = merged_data$p_value_threshold,
      category = merged_data$category,
      sample_size = merged_data$sample_size,
      cis_trans = merged_data$cis_trans,
      reference_build = reference_builds$GRCh38,
      ld_block = paths$ld_block,
      variant_type = merged_data$variant_type,
      coverage = merged_data$coverage,
      passes_p_value_threshold = merged_data$passes_p_value_threshold
    )

    if (!dir.exists(paths$ld_block_data)) dir.create(paths$ld_block_data, recursive = T)
    extracted_studies_file <- paths$extracted_studies

    if (file.exists(extracted_studies_file)) {
      existing_extracted_studies <- vroom::vroom(extracted_studies_file, show_col_types = F)
      if (!"passes_p_value_threshold" %in% names(existing_extracted_studies)) {
        existing_extracted_studies$passes_p_value_threshold <- TRUE
      }
      extracted_studies <- rbind(existing_extracted_studies, extracted_studies)
      # a re-extracted study replaces its earlier row for the same extracted file
      extracted_studies <- extracted_studies[
        !duplicated(extracted_studies[, c("study", "file")], fromLast = TRUE),
      ]
    }

    vroom::vroom_write(extracted_studies, extracted_studies_file)
    return()
  })

  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_blocks$ld_block <- ld_info$block
  ld_blocks$data_dir <- ld_info$ld_block_data

  all_updated_ld_blocks <- ld_blocks |>
    dplyr::filter(
      dir.exists(data_dir) &
        file.exists(file.path(data_dir, ld_block_file_basenames()$extracted_studies))
    ) |>
    dplyr::arrange(chr)

  vroom::vroom_write(all_updated_ld_blocks, args$output_file)
  return()
}

invisible(main())
