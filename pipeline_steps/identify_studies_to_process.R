setwd("pipeline_steps")
source("constants.R")

minimum_snps_in_opengwas_study <- 1000000

study_list <- vroom::vroom(
  "data/study_list.csv",
  show_col_types = F,
  col_types = vroom::cols(
    processing_complete = vroom::col_logical(),
    extract_all_ld_blocks = vroom::col_logical(),
    rare_variant_type = vroom::col_character()
  )
)
studies_to_ignore <- vroom::vroom("data/ignore_studies.tsv", delim = "\t", show_col_types = F)
rare_studies_to_ignore <- vroom::vroom("data/ignore_studies_rare.tsv", delim = "\t", show_col_types = F)
studies_processed_file <- glue::glue("{current_results_dir}/studies_processed.tsv.gz")

if (!is.na(TEST_RUN)) {
  study_list <- vroom::vroom(
    "../tests/data/study_list.csv",
    show_col_types = F,
    col_types = vroom::cols(
      processing_complete = vroom::col_logical(),
      extract_all_ld_blocks = vroom::col_logical(),
      rare_variant_type = vroom::col_character()
    )
  )
}
if (file.exists(studies_processed_file)) {
  studies_processed <- vroom::vroom(studies_processed_file, delim = "\t", show_col_types = F)
} else {
  studies_processed <- data.frame(study_name = NA)
}

main <- function() {
  if (!dir.exists(pipeline_metadata_dir)) dir.create(pipeline_metadata_dir)
  validate_study_list(study_list)

  study_list_to_process <- study_list |>
    dplyr::filter(processing_complete == FALSE)
  message(glue::glue(
    "Processing {nrow(study_list_to_process)} of {nrow(study_list)} study_list entries ",
    "(processing_complete = FALSE)"
  ))

  opengwas_entries <- dplyr::filter(study_list_to_process, data_format == data_formats$opengwas)
  besd_entries <- dplyr::filter(study_list_to_process, data_format == data_formats$besd)
  tsv_entries <- dplyr::filter(study_list_to_process, data_format == data_formats$tsv)
  summary_stats_entries <- dplyr::filter(study_list_to_process, data_format == data_formats$summary_stats)
  ogquery_entries <- dplyr::filter(study_list_to_process, data_format == data_formats$ogquery)

  if (nrow(study_list_to_process) == 0) {
    message("Found 0 new studies to process")
    write_studies_to_process(data.frame())
    return()
  }

  opengwas_studies_to_process <- calculate_opengwas_studies_to_process(opengwas_entries)
  besd_studies_to_process <- calculate_besd_studies_to_process(besd_entries)
  tsv_studies_to_process <- calculate_tsv_studies_to_process(tsv_entries)
  summary_stats_studies_to_process <- calculate_summary_stats_studies_to_process(summary_stats_entries)
  ogquery_studies_to_process <- calculate_ogquery_studies_to_process(ogquery_entries)

  # Filter out studies that have already been processed or are to be ignored
  studies_to_process <- dplyr::bind_rows(
    opengwas_studies_to_process,
    besd_studies_to_process,
    tsv_studies_to_process,
    summary_stats_studies_to_process,
    ogquery_studies_to_process
  )

  if (nrow(studies_to_process) == 0 || !"study_name" %in% colnames(studies_to_process)) {
    message("Found 0 new studies to process")
    write_studies_to_process(studies_to_process)
    return()
  }

  duplicated_study_names <- duplicated(studies_to_process$study_name)
  if (any(duplicated_study_names)) {
    stop(glue::glue("Error: study names are not unique {studies_to_process$study_name[duplicated_study_names]}"))
  }

  studies_to_process <- studies_to_process |>
    dplyr::filter(!study_name %in% studies_processed$study_name) |>
    dplyr::filter(!study_name %in% studies_to_ignore$study) |>
    dplyr::filter(!study_name %in% rare_studies_to_ignore$study)

  message(paste("Found", nrow(studies_to_process), "new studies to process"))
  write_studies_to_process(studies_to_process)
  return()
}

write_studies_to_process <- function(studies_to_process) {
  output_file <- pipeline_metadata_file_paths()$studies_to_process
  print(output_file)
  vroom::vroom_write(studies_to_process, output_file)
  return()
}

validate_study_list <- function(study_list) {
  study_sources <- vroom::vroom("data/study_sources.csv", show_col_types = F)

  # summary_stats and ogquery sources come from their metadata.csv, not study_sources.csv
  metadata_csv_formats <- c(data_formats$summary_stats, data_formats$ogquery)
  static_source_rows <- dplyr::filter(study_list, !data_format %in% metadata_csv_formats)
  if (!all(static_source_rows$source %in% study_sources$source)) {
    stop("Error: study_list and study_sources are not compatible")
  }
  if (!all(study_list$data_type %in% data_types)) stop("Error: some data_type values in study_list are not valid")
  if (!all(study_list$data_format %in% data_formats)) stop("Error: some data_format values in study_list are not valid")
  if (!all(study_list$variant_type %in% variant_types)) {
    stop("Error: some variant_type values in study_list are not valid")
  }
  if (!all(study_list$bespoke_parsing %in% bespoke_parsing_options)) {
    stop("Error: some bespoke_parsing values in study_list are not valid")
  }
  if (!all(study_list$reference_build %in% reference_builds)) {
    stop("Error: some reference_build values in study_list are not valid")
  }
  if (!all(study_list$coverage %in% coverage_types)) stop("Error: some coverage values in study_list are not valid")
  if (!all(study_list$metadata_type %in% metadata_types)) {
    stop("Error: some metadata_type values in study_list are not valid")
  }
  metadata_csv_rows <- dplyr::filter(study_list, data_format %in% metadata_csv_formats)
  if (nrow(metadata_csv_rows) > 0 && !all(metadata_csv_rows$metadata_type == metadata_types$csv)) {
    stop("Error: summary_stats and ogquery data_formats require metadata_type=csv")
  }
  if (!"processing_complete" %in% colnames(study_list)) {
    stop("Error: study_list must include a processing_complete column")
  }
  if (!all(study_list$processing_complete %in% c(TRUE, FALSE))) {
    stop("Error: processing_complete must be TRUE or FALSE for all study_list rows")
  }
  if (!"extract_all_ld_blocks" %in% colnames(study_list)) {
    stop("Error: study_list must include an extract_all_ld_blocks column")
  }
  if (!all(study_list$extract_all_ld_blocks %in% c(TRUE, FALSE))) {
    stop("Error: extract_all_ld_blocks must be TRUE or FALSE for all study_list rows")
  }
  if (!"rare_variant_type" %in% colnames(study_list)) {
    stop("Error: study_list must include a rare_variant_type column")
  }
  rare_variant_types <- setdiff(unlist(variant_types), variant_types$common)
  if (!all(is.na(study_list$rare_variant_type) | study_list$rare_variant_type %in% rare_variant_types)) {
    stop("Error: rare_variant_type must be empty or one of: ", paste(rare_variant_types, collapse = ", "))
  }
  if (any(!is.na(study_list$rare_variant_type) & !study_list$data_format %in% metadata_csv_formats)) {
    stop("Error: rare_variant_type can only be set on summary_stats or ogquery study_list rows")
  }
}

#' calculate_besd_studies_to_process
#' study ids should be in the format of <data_source>-<specifier>-<gene>
#' ex: gtex-liver-ENSG00000269981
#' NOTE: all underscores _ will be turned into dashes -
calculate_besd_studies_to_process <- function(entries) {
  if (nrow(entries) == 0) {
    return(data.frame())
  }
  expanded_studies <- apply(entries, 1, function(entry) {
    file_regex <- glue::glue('{entry[["data_location"]]}/{entry[["id_pattern"]]}')
    data_source <- basename(entry["data_location"])
    all_studies <- Sys.glob(file_regex)
    all_studies <- all_studies[!file.info(all_studies)$isdir]
    studies_without_extensions <- unique(tools::file_path_sans_ext(all_studies))

    if (length(all_studies) == 0) {
      return(data.frame())
    }

    return(data.frame(
      data_type = entry[["data_type"]],
      source = entry[["source"]],
      data_format = entry[["data_format"]],
      bespoke_parsing = entry[["bespoke_parsing"]],
      reference_build = entry[["reference_build"]],
      data_source = data_source,
      study = studies_without_extensions,
      directory = entry[["data_location"]],
      p_value_threshold = entry[["p_value_threshold"]],
      ancestry = entry[["ancestry"]],
      variant_type = entry[["variant_type"]],
      coverage = entry[["coverage"]],
      extract_all_ld_blocks = as.logical(entry[["extract_all_ld_blocks"]])
    ))
  }) |> dplyr::bind_rows()

  if (length(expanded_studies) == 0) {
    return(data.frame())
  }

  return(apply(expanded_studies, 1, function(besd_study) {
    all_files_present <- Sys.glob(glue::glue('{besd_study["study"]}.*'))
    if (length(all_files_present) < 4) {
      stop(paste("BESD study must include besd, epi, esi, and json files:", besd_study["study"]))
    }

    metadata <- jsonlite::fromJSON(glue::glue('{besd_study["study"]}.json'))

    if (is.null(metadata$tissue) || is.null(metadata$sample_size)) {
      stop(paste("json file is missing tissue or sample_size", besd_study["study"]))
    }

    epi <- vroom::vroom(glue::glue('{besd_study["study"]}.epi'), col_names = F, show_col_types = F) |>
      dplyr::mutate(X1 = suppressWarnings(as.numeric(X1))) |>
      dplyr::filter(suppressWarnings(X1 %in% seq(1, 22)))

    probes <- epi$X2
    genes <- epi$X5
    ensgs <- ifelse(grepl("ENSG", epi$X2), sub(".*(ENSG\\d+).*", "\\1", epi$X2), NA)

    specifier <- basename(besd_study["study"])
    studies <- paste(besd_study["data_source"], specifier, probes, sep = "-")
    studies <- gsub("_", "-", studies)
    studies <- gsub("\\.", "-", studies)
    traits <- studies

    trait_names <- create_besd_trait_names(studies, besd_study, metadata, probes, genes, epi)

    data_study_dir <- glue::glue("{data_dir}study/{studies}/")

    category <- ifelse(is.null(metadata$category), study_categories$continuous, tolower(metadata$category))
    tissue <- ifelse(is.null(metadata$tissue), NA, metadata$tissue)
    cell_type <- ifelse(is.null(metadata$cell_type) || length(metadata$cell_type) == 0, NA, metadata$cell_type)

    if (!is.na(cell_type) && !cell_type %in% cell_types) {
      stop(glue::glue("Error: cell_type is not valid: {cell_type}"))
    }

    return(data.frame(
      data_type = besd_study[["data_type"]],
      source = besd_study[["source"]],
      data_format = besd_study[["data_format"]],
      study_name = studies,
      trait = traits,
      trait_name = trait_names,
      ancestry = besd_study[["ancestry"]],
      sample_size = metadata$sample_size,
      category = category,
      study_location = besd_study[["study"]],
      extracted_location = data_study_dir,
      reference_build = besd_study[["reference_build"]],
      p_value_threshold = format(besd_study[["p_value_threshold"]], scientific = FALSE),
      variant_type = besd_study[["variant_type"]],
      probe = probes,
      gene = genes,
      ensg = ensgs,
      tissue = tissue,
      cell_type = cell_type,
      coverage = besd_study[["coverage"]],
      heritability = NA,
      heritability_se = NA,
      extract_all_ld_blocks = as.logical(besd_study[["extract_all_ld_blocks"]])
    ))
  }) |>
    dplyr::bind_rows())
}

calculate_opengwas_studies_to_process <- function(entries) {
  if (nrow(entries) == 0) {
    return(data.frame())
  }
  expanded_studies <- apply(entries, 1, function(entry) {
    file_regex <- glue::glue('{entry[["data_location"]]}/{entry[["id_pattern"]]}')
    all_directories <- Sys.glob(file_regex)
    return(data.frame(
      data_type = entry[["data_type"]],
      source = entry[["source"]],
      directory = all_directories,
      reference_build = entry[["reference_build"]],
      ancestry = entry[["ancestry"]],
      p_value_threshold = entry[["p_value_threshold"]],
      data_format = entry[["data_format"]],
      variant_type = entry[["variant_type"]],
      coverage = entry[["coverage"]],
      extract_all_ld_blocks = as.logical(entry[["extract_all_ld_blocks"]])
    ))
  }) |> dplyr::bind_rows()

  processing_information <- apply(expanded_studies, 1, function(opengwas_study) {
    directory <- opengwas_study[["directory"]]
    study <- basename(directory)
    new_study_name <- gsub("_", "-", study)
    data_study_dir <- glue::glue("{data_dir}study/{new_study_name}/")

    ldsc_observed_h2 <- NA_real_
    ldsc_observed_h2_se <- NA_real_
    ldsc_file <- glue::glue("{directory}/ldsc.txt.log")
    if (file.exists(ldsc_file)) {
      ldsc_result <- readLines(ldsc_file)
      ldsc_observed_line <- ldsc_result[grepl("Total Observed scale h2", ldsc_result)]
      if (length(ldsc_observed_line) > 0) {
        ldsc_capture <- regmatches(
          ldsc_observed_line,
          regexec(
            "Total Observed scale h2:\\s*([-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?) \\(([-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\\)", # nolint: line_length_linter.
            ldsc_observed_line
          )
        )[[1]]
        if (length(ldsc_capture) == 3) {
          ldsc_observed_h2 <- suppressWarnings(as.numeric(ldsc_capture[2]))
          ldsc_observed_h2_se <- suppressWarnings(as.numeric(ldsc_capture[3]))
        }
      }
    }

    study_metadata <- jsonlite::fromJSON(glue::glue("{directory}/{study}.json"))
    ancestry <- study_metadata$population
    category <- ifelse(is.null(study_metadata$category), study_categories$continuous, tolower(study_metadata$category))

    if (is.null(ancestry) || ancestry != ancestry_map[[opengwas_study[["ancestry"]]]]) {
      return(data.frame())
    } else if (as.numeric(study_metadata$nsnp) < minimum_snps_in_opengwas_study) {
      return(data.frame())
    }
    if (is.null(study_metadata$sample_size)) {
      return(data.frame())
    }

    return(data.frame(
      data_type = opengwas_study[["data_type"]],
      data_format = opengwas_study[["data_format"]],
      source = opengwas_study[["source"]],
      study_name = new_study_name,
      trait = new_study_name,
      trait_name = study_metadata$trait,
      ancestry = reverse_ancestry_map[[ancestry]],
      sample_size = study_metadata$sample_size,
      category = category,
      study_location = directory,
      extracted_location = data_study_dir,
      reference_build = opengwas_study[["reference_build"]],
      p_value_threshold = format(opengwas_study[["p_value_threshold"]], scientific = FALSE),
      variant_type = opengwas_study[["variant_type"]],
      gene = NA,
      probe = NA,
      tissue = NA,
      cell_type = NA,
      coverage = opengwas_study[["coverage"]],
      heritability = ldsc_observed_h2,
      heritability_se = ldsc_observed_h2_se,
      extract_all_ld_blocks = as.logical(opengwas_study[["extract_all_ld_blocks"]])
    ))
  }) |>
    dplyr::bind_rows()

  return(processing_information)
}

calculate_tsv_studies_to_process <- function(entries) {
  if (nrow(entries) == 0) {
    return(data.frame())
  }

  expanded_studies <- apply(entries, 1, function(entry) {
    metadata_file <- glue::glue('{entry[["data_location"]]}/metadata.tsv')
    if (!file.exists(metadata_file)) {
      stop(glue::glue("metadata file is missing: {metadata_file}"))
    }

    tsv_metadata <- vroom::vroom(metadata_file, show_col_types = F) |>
      dplyr::filter(grepl(entry[["id_pattern"]], study_location)) |>
      dplyr::mutate(study_name = gsub("_", "-", study_name))

    data_study_dir <- glue::glue("{data_dir}study/{tsv_metadata$study_name}/")

    return(data.frame(
      data_type = entry[["data_type"]],
      data_format = entry[["data_format"]],
      source = entry[["source"]],
      study_name = tsv_metadata$study_name,
      trait = tsv_metadata$study_name,
      trait_name = tsv_metadata$trait,
      ancestry = entry[["ancestry"]],
      sample_size = tsv_metadata$sample_size,
      category = tsv_metadata$category,
      study_location = tsv_metadata$study_location,
      extracted_location = data_study_dir,
      reference_build = entry[["reference_build"]],
      p_value_threshold = format(entry[["p_value_threshold"]], scientific = FALSE),
      variant_type = entry[["variant_type"]],
      gene = ifelse(entry[["data_type"]] != data_types$phenotype, tsv_metadata$gene, NA),
      probe = NA,
      tissue = ifelse(entry[["data_type"]] != data_types$phenotype, tsv_metadata$tissue, NA),
      cell_type = NA,
      coverage = entry[["coverage"]],
      heritability = NA,
      heritability_se = NA,
      extract_all_ld_blocks = as.logical(entry[["extract_all_ld_blocks"]])
    ))
  }) |>
    dplyr::bind_rows()

  return(expanded_studies)
}

#' calculate_summary_stats_studies_to_process
#' Discovers delimited summary-stat files described by metadata.csv under data_location.
#' Each metadata row mirrors the worker upload JSON fields (sample size, category, column map, etc.).
calculate_summary_stats_studies_to_process <- function(entries) {
  if (nrow(entries) == 0) {
    return(data.frame())
  }

  expanded_studies <- apply(entries, 1, function(entry) {
    if (entry[["metadata_type"]] != metadata_types$csv) {
      stop(glue::glue(
        "summary_stats data_format requires metadata_type=csv (got {entry[['metadata_type']]})"
      ))
    }

    metadata_file <- glue::glue('{entry[["data_location"]]}/metadata.csv')
    if (!file.exists(metadata_file)) {
      stop(glue::glue("metadata file is missing: {metadata_file}"))
    }

    required_meta_cols <- c(
      "study_name", "file_location", "trait", "sample_size", "category", "file_type",
      "source", "name", "url", "doi"
    )
    summary_metadata <- vroom::vroom(metadata_file, show_col_types = F)
    missing_cols <- setdiff(required_meta_cols, colnames(summary_metadata))
    if (length(missing_cols) > 0) {
      stop(glue::glue(
        "metadata.csv is missing required columns: {paste(missing_cols, collapse = ', ')}"
      ))
    }

    summary_metadata <- summary_metadata |>
      dplyr::filter(grepl(entry[["id_pattern"]], study_name)) |>
      dplyr::mutate(
        study_name = gsub("_", "-", study_name),
        source = gsub("_", "-", source),
        url = ifelse(is.na(url), "", as.character(url)),
        doi = ifelse(is.na(doi), "", as.character(doi))
      )

    if (nrow(summary_metadata) == 0) {
      return(data.frame())
    }

    if (any(is.na(summary_metadata$source) | summary_metadata$source == "")) {
      stop(glue::glue("metadata.csv has rows with missing source: {metadata_file}"))
    }
    if (any(is.na(summary_metadata$name) | summary_metadata$name == "")) {
      stop(glue::glue("metadata.csv has rows with missing source name: {metadata_file}"))
    }

    summary_metadata$file_location <- ifelse(
      grepl("^(/|[A-Za-z]:)", summary_metadata$file_location),
      summary_metadata$file_location,
      file.path(entry[["data_location"]], summary_metadata$file_location)
    )

    missing_files <- summary_metadata$file_location[!file.exists(summary_metadata$file_location)]
    if (length(missing_files) > 0) {
      stop(glue::glue("summary stats files missing: {paste(missing_files, collapse = ', ')}"))
    }

    invalid_file_types <- setdiff(unique(summary_metadata$file_type), unlist(extraction_file_types))
    if (length(invalid_file_types) > 0) {
      stop(glue::glue(
        "metadata.csv has unsupported file_type values: {paste(invalid_file_types, collapse = ', ')}"
      ))
    }

    data_study_dir <- glue::glue("{data_dir}study/{summary_metadata$study_name}/")
    column_names_json <- vapply(seq_len(nrow(summary_metadata)), function(i) {
      row <- summary_metadata[i, , drop = FALSE]
      cols <- lapply(summary_stats_column_map_fields, function(field) {
        if (!field %in% colnames(row)) {
          return(NULL)
        }
        val <- row[[field]]
        if (is.null(val) || length(val) == 0 || is.na(val) || val == "") {
          return(NULL)
        }
        return(as.character(val))
      })
      names(cols) <- summary_stats_column_map_fields
      cols <- Filter(Negate(is.null), cols)
      return(as.character(jsonlite::toJSON(cols, auto_unbox = TRUE)))
    }, character(1))

    summary_stats_studies <- data.frame(
      data_type = entry[["data_type"]],
      data_format = entry[["data_format"]],
      source = summary_metadata$source,
      study_name = summary_metadata$study_name,
      trait = summary_metadata$study_name,
      trait_name = summary_metadata$trait,
      ancestry = entry[["ancestry"]],
      sample_size = summary_metadata$sample_size,
      category = tolower(summary_metadata$category),
      study_location = summary_metadata$file_location,
      extracted_location = data_study_dir,
      reference_build = entry[["reference_build"]],
      p_value_threshold = format(entry[["p_value_threshold"]], scientific = FALSE),
      variant_type = entry[["variant_type"]],
      gene = NA,
      probe = NA,
      tissue = NA,
      cell_type = NA,
      coverage = entry[["coverage"]],
      heritability = NA,
      heritability_se = NA,
      extract_all_ld_blocks = as.logical(entry[["extract_all_ld_blocks"]]),
      file_type = summary_metadata$file_type,
      column_names = column_names_json
    )

    return(add_rare_halves(summary_stats_studies, entry))
  }) |>
    dplyr::bind_rows()

  return(expanded_studies)
}

#' add_rare_halves
#' A GWAS with rare variants (its study_list row sets rare_variant_type) is also processed as {name}-rare, which
#' shares {name}'s trait
add_rare_halves <- function(studies, entry) {
  if (is.na(entry[["rare_variant_type"]])) {
    return(studies)
  }
  rare_studies <- studies |>
    dplyr::mutate(
      study_name = paste0(study_name, "-rare"),
      variant_type = entry[["rare_variant_type"]],
      extracted_location = paste0(data_dir, "study/", study_name, "/"),
      extract_all_ld_blocks = FALSE
    )
  return(dplyr::bind_rows(studies, rare_studies))
}

#' calculate_ogquery_studies_to_process
#' Lists the analyses of OpenGWAS Store Releases described by metadata.csv under data_location. Each row names a
#' release (release_location) and one of its analyses (analysis_id); extract_regions_from_ogquery.R reads it from
#' study_location, {release_location}#{analysis_id}.
calculate_ogquery_studies_to_process <- function(entries) {
  if (nrow(entries) == 0) {
    return(data.frame())
  }

  expanded_studies <- apply(entries, 1, function(entry) {
    metadata_file <- glue::glue('{entry[["data_location"]]}/metadata.csv')
    if (!file.exists(metadata_file)) {
      stop(glue::glue("metadata file is missing: {metadata_file}"))
    }

    required_meta_cols <- c(
      "study_name", "release_location", "analysis_id", "trait", "sample_size", "category",
      "source", "name", "url", "doi"
    )
    ogquery_metadata <- vroom::vroom(metadata_file, show_col_types = F)
    missing_cols <- setdiff(required_meta_cols, colnames(ogquery_metadata))
    if (length(missing_cols) > 0) {
      stop(glue::glue("metadata.csv is missing required columns: {paste(missing_cols, collapse = ', ')}"))
    }

    ogquery_metadata <- ogquery_metadata |>
      dplyr::filter(grepl(entry[["id_pattern"]], study_name)) |>
      dplyr::mutate(
        study_name = gsub("_", "-", study_name),
        source = gsub("_", "-", source),
        url = ifelse(is.na(url), "", as.character(url)),
        doi = ifelse(is.na(doi), "", as.character(doi))
      )

    if (nrow(ogquery_metadata) == 0) {
      return(data.frame())
    }

    if (any(is.na(ogquery_metadata$source) | ogquery_metadata$source == "")) {
      stop(glue::glue("metadata.csv has rows with missing source: {metadata_file}"))
    }
    if (any(is.na(ogquery_metadata$name) | ogquery_metadata$name == "")) {
      stop(glue::glue("metadata.csv has rows with missing source name: {metadata_file}"))
    }

    ogquery_metadata$release_location <- ifelse(
      grepl("^/", ogquery_metadata$release_location),
      ogquery_metadata$release_location,
      file.path(entry[["data_location"]], ogquery_metadata$release_location)
    )

    for (release_location in unique(ogquery_metadata$release_location)) {
      manifest_file <- file.path(release_location, "manifest.json")
      analyses_file <- file.path(release_location, "analyses.tsv")
      if (!file.exists(manifest_file) || !file.exists(analyses_file)) {
        stop(glue::glue("{release_location} is not an OpenGWAS Store Release (needs manifest.json and analyses.tsv)"))
      }

      manifest <- jsonlite::fromJSON(manifest_file)
      if (!manifest$format_version %in% ogquery_format_versions) {
        stop(glue::glue(
          "{release_location} has format_version {manifest$format_version}, ",
          "but only {paste(ogquery_format_versions, collapse = ', ')} can be read"
        ))
      }
      release_build <- ifelse(tolower(manifest$reference_assembly) %in% c("grch38", "hg38"), "GRCh38", "GRCh37")
      if (release_build != entry[["reference_build"]]) {
        stop(glue::glue(
          "{release_location} is {manifest$reference_assembly}, ",
          "but its study_list row says {entry[['reference_build']]}"
        ))
      }

      release_analyses <- vroom::vroom(analyses_file, show_col_types = F, col_select = "analysis_id")
      wanted_analyses <- ogquery_metadata$analysis_id[ogquery_metadata$release_location == release_location]
      missing_analyses <- setdiff(wanted_analyses, release_analyses$analysis_id)
      if (length(missing_analyses) > 0) {
        stop(glue::glue("analyses not in {release_location}: {paste(missing_analyses, collapse = ', ')}"))
      }
    }

    ogquery_studies <- data.frame(
      data_type = entry[["data_type"]],
      data_format = entry[["data_format"]],
      source = ogquery_metadata$source,
      study_name = ogquery_metadata$study_name,
      trait = ogquery_metadata$study_name,
      trait_name = ogquery_metadata$trait,
      ancestry = entry[["ancestry"]],
      sample_size = ogquery_metadata$sample_size,
      category = tolower(ogquery_metadata$category),
      study_location = paste0(ogquery_metadata$release_location, "#", ogquery_metadata$analysis_id),
      extracted_location = glue::glue("{data_dir}study/{ogquery_metadata$study_name}/"),
      reference_build = entry[["reference_build"]],
      p_value_threshold = format(entry[["p_value_threshold"]], scientific = FALSE),
      variant_type = entry[["variant_type"]],
      gene = NA,
      probe = NA,
      tissue = NA,
      cell_type = NA,
      coverage = entry[["coverage"]],
      heritability = NA,
      heritability_se = NA,
      extract_all_ld_blocks = as.logical(entry[["extract_all_ld_blocks"]]),
      file_type = NA,
      column_names = NA
    )

    return(add_rare_halves(ogquery_studies, entry))
  }) |>
    dplyr::bind_rows()

  return(expanded_studies)
}

create_besd_trait_names <- function(studies, besd_study, metadata, probes, genes, epi) {
  if (besd_study["bespoke_parsing"] == "interval_sqtl") {
    if (metadata$cis_trans == cis_trans$cis_only) {
      interval_loc <- sub("^.*cis-(chr[^:]+-[^:]+:[^:]+).*$", "\\1", studies)
      interval_loc <- gsub("-", ":", interval_loc)
    } else if (metadata$cis_trans == cis_trans$trans_only) {
      interval_loc <- sub("^.*trans-(.*):clu.*$", "\\1", studies)
      interval_loc <- gsub("-", ":", interval_loc)
      interval_loc <- glue::glue("chr{interval_loc}")
    }
    trait_names <- glue::glue('{genes} {metadata$tissue} {data_type_names[[besd_study["data_type"]]]} {interval_loc}')
  } else if (besd_study["bespoke_parsing"] == "methqtl") {
    genes <- NA
    trait_names <- glue::glue('{metadata$tissue} {probes} {data_type_names[[besd_study["data_type"]]]}')
  } else {
    genes <- epi$X5
    trait_names <- glue::glue('{genes} {metadata$tissue} {data_type_names[[besd_study["data_type"]]]}')
  }

  return(trait_names)
}

main()
