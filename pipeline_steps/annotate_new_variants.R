source("constants.R")
source("vep_annotation_functions.R")

parser <- argparser::arg_parser("Annotate the compiled SNPs that are not yet in the VEP annotations file")
parser <- argparser::add_argument(
  parser,
  "--results_dir",
  help = "Results directory with the compiled results (e.g. $RESULTS_DIR/<PIPELINE_VERSION>/)",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--completed_output_file",
  help = "Sentinel file to write once annotation is complete",
  type = "character"
)
args <- argparser::parse_args(parser)

# Pipeline SNP ids with plain alleles; D/I codes and hashed long alleles can't be annotated
plain_snp_pattern <- "^([0-9]+):([0-9]+)_([ACGT]+)_([ACGT]+)$"

#' create_db drops every SNP that isn't in vep_annotations_hg38.tsv.gz, so the compiled SNPs that aren't in it yet
#' are annotated with VEP 112 and appended to it. SNPs VEP skips are still dropped by create_db.
main <- function() {
  compiled_snp_columns <- list(
    "study_extractions.tsv.gz" = "snp",
    "rare_results.tsv.gz" = "candidate_snp",
    "coloc_clustered_results.tsv.gz" = "snp"
  )
  compiled_snps <- lapply(names(compiled_snp_columns), function(file_name) {
    compiled <- vroom::vroom(
      file.path(args$results_dir, file_name),
      delim = "\t",
      col_types = vroom::cols(.default = "c"),
      show_col_types = F
    )
    return(compiled[[compiled_snp_columns[[file_name]]]])
  }) |>
    unlist() |>
    trimws() |>
    unique()
  compiled_snps <- compiled_snps[!is.na(compiled_snps) & compiled_snps != ""]

  existing <- vroom::vroom(vep_annotations_file, col_types = vroom::cols(.default = "c"), show_col_types = F)
  new_snps <- setdiff(compiled_snps, trimws(existing$snp))
  message(glue::glue("{length(new_snps)} of {length(compiled_snps)} compiled SNPs are not annotated yet"))
  if (length(new_snps) == 0) {
    vroom::vroom_write(data.frame(), args$completed_output_file)
    return()
  }

  snps_to_annotate <- new_snps[grepl(plain_snp_pattern, new_snps)]
  new_annotations <- existing[0, ]
  both_orientation_snps <- character(0)

  if (length(snps_to_annotate) > 0) {
    vep_dir <- tempfile("annotate_new_variants_")
    dir.create(vep_dir)
    vep_input_file <- file.path(vep_dir, "vep_input.txt")
    vep_output_file <- file.path(vep_dir, "vep_output.txt")

    # The pipeline id orders alleles alphabetically, so the reference allele isn't known: each SNP is written in both
    # orientations, and --check_ref skips the one that doesn't match the reference
    parts <- stringr::str_match(snps_to_annotate, plain_snp_pattern)
    vep_input <- data.frame(
      chr = rep(parts[, 2], 2),
      pos1 = rep(as.numeric(parts[, 3]), 2),
      pos2 = rep(as.numeric(parts[, 3]), 2),
      alleles = c(paste0(parts[, 4], "/", parts[, 5]), paste0(parts[, 5], "/", parts[, 4])),
      strand = "+",
      name = rep(snps_to_annotate, 2)
    ) |>
      to_vep_input() |>
      dplyr::arrange(as.numeric(chr), pos1) |>
      dplyr::mutate(dplyr::across(c(pos1, pos2), function(pos) format(pos, scientific = FALSE, trim = TRUE)))
    utils::write.table(vep_input, vep_input_file, row.names = FALSE, col.names = FALSE, quote = FALSE)

    message(glue::glue("Annotating {length(snps_to_annotate)} SNPs with VEP {vep_cache_version}"))
    run_vep(vep_input_file, vep_output_file, file.path(vep_dir, "vep_skipped.txt"))

    # An insertion has no reference bases for --check_ref to check, so both orientations of most indels pass. The
    # one matching a known variant's alleles (with a 1000 Genomes AF, then an rsid) is kept, then the deletion
    vep_output <- data.table::fread(
      vep_output_file,
      skip = "#Uploaded_variation",
      colClasses = "character",
      showProgress = FALSE
    ) |>
      dplyr::rename(Uploaded_variation = `#Uploaded_variation`) |>
      tibble::as_tibble() |>
      dplyr::mutate(
        has_af = grepl("(^|;)AF=", Extra),
        has_rsid = grepl("^rs", Existing_variation),
        is_deletion = !grepl("(^|;)REF_ALLELE=-(;|$)", Extra)
      ) |>
      dplyr::group_by(Uploaded_variation) |>
      dplyr::arrange(dplyr::desc(has_af), dplyr::desc(has_rsid), dplyr::desc(is_deletion), .by_group = TRUE)
    both_orientation_snps <- unique(vep_output$Uploaded_variation[duplicated(vep_output$Uploaded_variation)])

    new_annotations <- vep_output |>
      dplyr::slice(1) |>
      dplyr::ungroup() |>
      dplyr::select(-has_af, -has_rsid, -is_deletion) |>
      extract_columns() |>
      dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
    new_annotations <- new_annotations[, colnames(existing)]
    unlink(vep_dir, recursive = TRUE)
  }

  status_log <- data.frame(snp = new_snps) |>
    dplyr::mutate(status = dplyr::case_when(
      !snp %in% snps_to_annotate ~ "not attempted",
      snp %in% new_annotations$snp & snp %in% both_orientation_snps ~ "annotated (both orientations passed)",
      snp %in% new_annotations$snp ~ "annotated",
      TRUE ~ "skipped by VEP"
    ))
  log_file <- file.path(
    pipeline_metadata_dir,
    glue::glue("annotate_new_variants_log_{format(Sys.time(), '%Y%m%d_%H%M%S')}.tsv")
  )
  vroom::vroom_write(status_log, log_file)
  status_counts <- table(status_log$status)
  message(paste(names(status_counts), status_counts, sep = ": ", collapse = ", "), ". Log: ", log_file)

  duplicates <- new_annotations[
    duplicated(new_annotations$snp) | duplicated(new_annotations$display_snp) |
      new_annotations$snp %in% trimws(existing$snp) | new_annotations$display_snp %in% existing$display_snp,
  ]
  if (nrow(duplicates) > 0) {
    print(dplyr::select(duplicates, snp, display_snp))
    stop("ERROR: Found ", nrow(duplicates), " new annotations with duplicate snp or display_snp values.")
  }

  if (nrow(new_annotations) > 0) {
    # Written in full to a temp file, then renamed into place, so readers never see a partial file
    temp_file <- file.path(variant_annotation_dir, "vep_annotations_hg38.tmp.tsv.gz")
    previous_file <- file.path(variant_annotation_dir, "vep_annotations_hg38_previous.tsv.gz")
    vroom::vroom_write(dplyr::bind_rows(existing, new_annotations), temp_file)

    expected_rows <- nrow(existing) + nrow(new_annotations)
    written_rows <- nrow(vroom::vroom(temp_file, col_select = "snp", col_types = vroom::cols(.default = "c")))
    if (written_rows != expected_rows) {
      unlink(temp_file)
      stop(glue::glue("ERROR: wrote {written_rows} VEP annotations, expected {expected_rows}"))
    }
    if (!file.rename(vep_annotations_file, previous_file) || !file.rename(temp_file, vep_annotations_file)) {
      stop("ERROR: could not move the new VEP annotations file into place")
    }
    message(glue::glue("Added {nrow(new_annotations)} VEP annotations to {vep_annotations_file}"))
  }

  vroom::vroom_write(data.frame(), args$completed_output_file)
  return()
}

invisible(main())
