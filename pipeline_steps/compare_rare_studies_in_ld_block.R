source("constants.R")

# In the absence of a complex LD structure surrounding rare variant associations,
# compare WES and WGS studies by variant identifer alone
# for all studies with a significant hit within a given LD block

parser <- argparser::arg_parser("Compare rare variant sequencing studies per LD block")
parser <- argparser::add_argument(
  parser,
  "--ld_block",
  help = "LD block",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--completed_output_file",
  help = "Result file to save",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--worker_guid",
  help = "Worker GUID",
  type = "character",
  default = NA
)
parser <- argparser::add_argument(
  parser,
  "--gwas_upload_ids_to_compare",
  help = "Comma-separated list of GWAS upload GUIDs whose rare halves are included in the comparison",
  type = "character",
  default = NA
)
args <- argparser::parse_args(parser)

main <- function() {
  if (!is.na(args$worker_guid)) {
    update_directories_for_worker(args$worker_guid)
    gwas_upload_ids_to_compare <- character(0)
    raw_compare_arg <- args$gwas_upload_ids_to_compare
    if (!is.na(raw_compare_arg) && nchar(trimws(raw_compare_arg)) > 0) {
      gwas_upload_ids_to_compare <- strsplit(trimws(raw_compare_arg), "\\s*,\\s*")[[1]]
      gwas_upload_ids_to_compare <- gwas_upload_ids_to_compare[nchar(gwas_upload_ids_to_compare) > 0]
    }
    compare_worker_rare_studies(setdiff(gwas_upload_ids_to_compare, args$worker_guid))
    vroom::vroom_write(data.frame(), args$completed_output_file)
    return()
  }

  paths <- ld_block_file_paths(args$ld_block)
  metadata_paths <- pipeline_metadata_file_paths()
  block <- vroom::vroom(metadata_paths$updated_ld_blocks, show_col_types = F) |>
    dplyr::filter(data_dir == paths$ld_block_data)

  compare_rare_cache_file <- paths$compare_rare_cached
  standardised_file <- paths$standardised_studies
  if (file.exists(standardised_file)) {
    standardised_studies <- vroom::vroom(standardised_file, delim = "\t", show_col_types = F) |>
      dplyr::filter(variant_type != variant_types$common)
  }

  if (!file.exists(standardised_file) || nrow(block) == 0 || nrow(standardised_studies) == 0) {
    message(glue::glue("No rare studies to compare in LD region {paths$ld_block_data}, skipping."))
    vroom::vroom_write(data.frame(), args$completed_output_file)
    return()
  }

  already_run <- already_run_comparison(compare_rare_cache_file, standardised_studies)
  if (already_run && file.exists(paths$rare_significant_variants)) {
    vroom::vroom_write(data.frame(), args$completed_output_file)
    return()
  }

  standardised_studies$unique_study_id <- glue::glue(
    "{standardised_studies$study}_{file_prefix(standardised_studies$file)}"
  )

  studies_to_compare <- lapply(standardised_studies$file, function(file) {
    study <- vroom::vroom(file, show_col_types = F) |>
      dplyr::select(dplyr::any_of(standardised_gwas_columns))
    if (!"GENE" %in% names(study)) {
      study$GENE <- NA
    }
    study$GENE <- gsub("'", "", study$GENE)
    return(study)
  })
  names(studies_to_compare) <- standardised_studies$unique_study_id

  # Add unique study id as column
  studies_to_compare <- lapply(names(studies_to_compare), function(name) {
    study_name <- strsplit(name, "_")[[1]][1]
    study <- studies_to_compare[[name]]
    study$unique_study_id <- name
    study$file <- standardised_studies$file[match(study_name, standardised_studies$study)]
    return(study)
  })
  # Re-assign names
  names(studies_to_compare) <- standardised_studies$unique_study_id

  # The GWAS upload worker compares each upload with these, through the copy synced to the upload server
  rare_significant_variants <- lapply(seq_along(studies_to_compare), function(i) {
    return(
      studies_to_compare[[i]] |>
        dplyr::filter(P <= lowest_p_value_threshold) |>
        dplyr::mutate(study = standardised_studies$study[i]) |>
        dplyr::select(study, unique_study_id, SNP, BP, P, BETA, SE, EAF, GENE)
    )
  }) |>
    dplyr::bind_rows()
  vroom::vroom_write(rare_significant_variants, paths$rare_significant_variants)
  if (already_run) {
    vroom::vroom_write(data.frame(), args$completed_output_file)
    return()
  }

  message(glue::glue("Comparing {length(studies_to_compare)} rare variants in LD region {paths$ld_block_data}"))

  # All rare variants available in ld_block
  variants <- do.call("rbind", lapply(studies_to_compare, function(x) {
    return(x |> dplyr::select(SNP, P))
  })) |>
    dplyr::group_by(SNP) |>
    dplyr::summarise(min_P = min(P))

  message(glue::glue("Found {nrow(variants)} rare variants in LD region {paths$ld_block_data}"))

  # Compare rare variant hits across studies at given p-value threshold
  compare_results <- compare_by_variant(
    studies = studies_to_compare,
    variants = variants,
    P_thresh = lowest_p_value_threshold
  )

  if (nrow(compare_results) == 0) {
    message(glue::glue("No rare variants to compare in LD region {paths$ld_block_data}, skipping."))
    vroom::vroom_write(data.frame(), args$completed_output_file)
    return()
  }

  studies_to_cache <- data.frame(study = standardised_studies$study)

  vroom::vroom_write(compare_results, paths$compare_rare_results)
  vroom::vroom_write(studies_to_cache, compare_rare_cache_file)
  vroom::vroom_write(data.frame(), args$completed_output_file)
  return()
}

#' Worker mode: compares the upload's significant rare variants with the GP map's rare studies, read from the synced
#' rare_significant_variants file, and with the rare halves of the uploads it is compared with.
#' Every group found includes the upload, as only its significant variants are compared.
compare_worker_rare_studies <- function(gwas_upload_ids_to_compare) {
  paths <- ld_block_file_paths(args$ld_block)
  upload_rare <- read_upload_rare_studies(paths$standardised_studies, paste0(args$worker_guid, "-rare"))
  if (nrow(upload_rare) == 0 || !any(upload_rare$P <= lowest_p_value_threshold)) {
    message(glue::glue("{args$ld_block}: No significant rare variants in the upload, skipping."))
    return()
  }

  gp_map_rare <- data.frame()
  gp_map_rare_file <- main_pipeline_ld_block_file_paths(args$ld_block)$rare_significant_variants
  if (file.exists(gp_map_rare_file)) {
    gp_map_rare <- vroom::vroom(gp_map_rare_file, show_col_types = F, col_types = vroom::cols(GENE = "c")) |>
      dplyr::mutate(file = NA_character_) |>
      dplyr::select(SNP, BP, P, GENE, unique_study_id, file)
  }

  compare_uploads_rare <- lapply(gwas_upload_ids_to_compare, function(compare_guid) {
    compare_paths <- gwas_upload_ld_block_file_paths(compare_guid, args$ld_block)
    return(read_upload_rare_studies(compare_paths$standardised_studies, paste0(compare_guid, "-rare")))
  })

  # compare_by_variant reads unique_study_id per row, so each source can hold many studies
  studies_to_compare <- c(list(upload_rare, gp_map_rare), compare_uploads_rare)
  studies_to_compare <- Filter(function(studies) nrow(studies) > 0, studies_to_compare)

  variants <- upload_rare |>
    dplyr::group_by(SNP) |>
    dplyr::summarise(min_P = min(P))

  compare_results <- compare_by_variant(
    studies = studies_to_compare,
    variants = variants,
    P_thresh = lowest_p_value_threshold
  )
  message(glue::glue("{args$ld_block}: Found {nrow(compare_results)} rare result groups for the upload"))
  if (nrow(compare_results) > 0) {
    vroom::vroom_write(compare_results, paths$compare_rare_results)
  }
  return()
}

#' Reads an upload's rare half standardised in this block, as one data frame with a unique_study_id per row
read_upload_rare_studies <- function(standardised_studies_file, rare_study_name) {
  if (!file.exists(standardised_studies_file)) {
    return(data.frame())
  }
  standardised_studies <- vroom::vroom(standardised_studies_file, delim = "\t", show_col_types = F) |>
    dplyr::filter(study == rare_study_name)

  rare_studies <- lapply(seq_len(nrow(standardised_studies)), function(i) {
    file <- standardised_studies$file[i]
    study <- vroom::vroom(file, show_col_types = F) |>
      dplyr::select(dplyr::any_of(c("SNP", "BP", "P", "GENE")))
    if (!"GENE" %in% names(study)) {
      study$GENE <- NA
    }
    study$GENE <- gsub("'", "", study$GENE)
    study$unique_study_id <- paste0(rare_study_name, "_", file_prefix(file))
    study$file <- file
    return(study)
  })
  return(dplyr::bind_rows(rare_studies))
}

already_run_comparison <- function(compare_rare_cache_file, standardised_studies) {
  if (file.exists(compare_rare_cache_file)) {
    compare_rare_cache <- vroom::vroom(compare_rare_cache_file, delim = "\t", show_col_types = F)
    already_run <- setdiff(standardised_studies$study, compare_rare_cache$study)
    if (length(already_run) == 0) {
      message("No new rare studies to compare, skipping.")
      return(TRUE)
    }
  }
  return(FALSE)
}

compare_by_variant <- function(studies, variants, P_thresh) {
  variants_keep <- variants |>
    dplyr::filter(min_P <= P_thresh) |>
    dplyr::pull(SNP)
  if (length(variants_keep) == 0 || length(studies) == 0) {
    return(data.frame())
  }

  # One pass over every study, then split by variant: filtering each study once per variant took hours in blocks
  # with thousands of rare studies. split() keeps the study order within each variant.
  significant_rows <- lapply(studies, function(study) {
    study <- dplyr::filter(study, SNP %in% variants_keep & P <= P_thresh) |>
      dplyr::select(SNP, unique_study_id, BP, P, GENE, file) |>
      dplyr::mutate(GENE = as.character(GENE))
    return(study)
  }) |>
    dplyr::bind_rows()
  rows_by_variant <- split(
    dplyr::select(significant_rows, -SNP),
    factor(significant_rows$SNP, levels = unique(variants_keep))
  )

  compare_wide <- list()
  for (var in unique(variants_keep)) {
    found_studies <- rows_by_variant[[var]]

    if (nrow(found_studies) <= 1) {
      next
    }

    # Update unique study id to include the new BP value, to avoid duplicates
    new_bp <- strsplit(var, ":")[[1]][2]
    new_bp <- gsub("_", "-", new_bp)
    found_studies$unique_study_id <- sub("(.*)_\\d+", paste0("\\1_", new_bp), found_studies$unique_study_id)

    compare_wide[[var]] <- data.frame(
      traits = paste(found_studies$unique_study_id, collapse = ", "),
      candidate_snp = var,
      min_ps = paste(found_studies$P, collapse = ", "),
      genes = paste(found_studies$GENE, collapse = ", "),
      ld_block = args$ld_block,
      files = paste(found_studies$file, collapse = ", ")
    )
  }

  if (length(compare_wide) == 0) {
    return(data.frame())
  }
  return(do.call(rbind, unname(compare_wide)))
}

main()
