#' Compile results from pipeline
#'
#' This function compiles the results from the pipeline into a series of files
#' * compiled_coloc_pairwise_results.tsv
#' * compiled_study_extractions.tsv
#' * compiled_coloc_clustered_results.tsv
#' * compiled_associations.tsv
#' * compiled_rare_results.tsv (the upload's rare half, {guid}-rare, grouped with rare studies at the same variant)
#' * gwas_with_lbfs.tsv.gz
#' * compiled_compare_updates.json (each compared upload's view of this run, so the API can update it too)
#'
#' The files are written to the extracted_study_dir directory and also uploaded to the Oracle bucket.
#'
#' @param gwas_info A list containing the GWAS information.
#' @return A list containing the compiled results.
compile_results <- function(gwas_info) {
  ld_block_dirs <- list.dirs(ld_block_data_dir, recursive = TRUE, full.names = TRUE) |>
    (\(dirs) dirs[!dirs %in% dirname(dirs[-1])])()

  compiled_coloc_pairwise_results_file <- glue::glue("{extracted_study_dir}/compiled_coloc_pairwise_results.tsv")
  compiled_study_extractions_file <- glue::glue("{extracted_study_dir}/compiled_extracted_studies.tsv")
  compiled_coloc_clustered_results_file <- glue::glue("{extracted_study_dir}/compiled_coloc_clustered_results.tsv")
  compiled_associations_file <- glue::glue("{extracted_study_dir}/compiled_associations.tsv")
  compiled_rare_results_file <- glue::glue("{extracted_study_dir}/compiled_rare_results.tsv")
  lbfs_concatenated_file <- glue::glue("{extracted_study_dir}/gwas_with_lbfs.tsv.gz")
  compiled_compare_updates_file <- glue::glue("{extracted_study_dir}/compiled_compare_updates.json")

  finemapped_studies_files <- Filter(
    function(file) file.exists(file),
    file.path(ld_block_dirs, ld_block_file_basenames()$finemapped_studies)
  )
  compare_guids <- gwas_info$metadata$gwas_upload_ids_to_compare
  if (is.null(compare_guids)) compare_guids <- gwas_info$metadata$compare_with_upload_guids
  if (is.null(compare_guids)) compare_guids <- character(0)
  compare_guids <- as.character(unlist(compare_guids))
  compare_guids <- setdiff(compare_guids, gwas_info$metadata$guid)
  if (length(compare_guids) > 0) {
    ld_blocks <- sub(paste0("^", ld_block_data_dir), "", ld_block_dirs)
    compare_files <- as.character(outer(
      compare_guids,
      ld_blocks,
      function(guid, block) gwas_upload_ld_block_file_paths(guid, block)$finemapped_studies
    ))
    finemapped_studies_files <- c(finemapped_studies_files, Filter(file.exists, compare_files))
  }

  if (length(finemapped_studies_files) > 0) {
    all_finemapped_studies <- lapply(finemapped_studies_files, function(file) {
      se_result <- data.table::fread(
        file,
        showProgress = FALSE,
        colClasses = list(character = c("chr", "snp", "study", "unique_study_id"))
      ) |>
        dplyr::filter(min_p <= gwas_info$metadata$p_value_threshold)
      return(se_result)
    }) |>
      data.table::rbindlist(fill = TRUE)
    study_extractions <- all_finemapped_studies |> dplyr::filter(study == gwas_info$metadata$guid)
  } else {
    flog.warn(paste(gwas_info$metadata$guid, "No finemapped study files found"))
    study_extractions <- data.table::data.table()
    all_finemapped_studies <- data.table::data.table()
  }

  all_snps_in_ld_blocks <- study_extractions |>
    dplyr::distinct(snp) |>
    dplyr::pull(snp)

  coloc_clustered_results_files <- Filter(
    function(file) file.exists(file),
    file.path(ld_block_dirs, ld_block_file_basenames()$clustered)
  )
  if (length(coloc_clustered_results_files) > 0) {
    all_coloc_clustered_results <- lapply(coloc_clustered_results_files, function(file) {
      return(data.table::fread(file, showProgress = FALSE))
    }) |>
      data.table::rbindlist(fill = TRUE)
  } else {
    all_coloc_clustered_results <- data.table::data.table()
  }

  # Only this run's block dirs: compare uploads' own pairwise results are seeded into them by the coloc step
  coloc_pairwise_results_files <- Filter(
    function(file) file.exists(file),
    file.path(ld_block_dirs, ld_block_file_basenames()$coloc_pairwise)
  )
  view_guids <- c(gwas_info$metadata$guid, compare_guids)
  if (length(coloc_pairwise_results_files) > 0) {
    all_coloc_pairwise_results <- lapply(coloc_pairwise_results_files, function(file) {
      cp_result <- fread_gz(file) |>
        dplyr::filter(study_a %in% view_guids | study_b %in% view_guids) |>
        dplyr::filter(PP.H4.abf >= posterior_prob_threshold_minimum & ignore == FALSE) |>
        dplyr::select(
          study_a,
          study_b,
          unique_study_a,
          unique_study_b,
          PP.H3.abf,
          PP.H4.abf,
          ld_block,
          false_positive,
          false_negative,
          ignore
        )
      return(cp_result)
    }) |>
      data.table::rbindlist(fill = TRUE)
  } else {
    all_coloc_pairwise_results <- data.table::data.table()
  }

  own_view <- select_results_for_guid(
    gwas_info$metadata$guid,
    all_finemapped_studies,
    all_coloc_clustered_results,
    all_coloc_pairwise_results
  )
  coloc_clustered_results <- own_view$coloc_clustered_results
  coloc_pairwise_results <- own_view$coloc_pairwise_results
  vroom::vroom_write(coloc_clustered_results, compiled_coloc_clustered_results_file)

  # A compare upload's view replaces its results only in blocks where both it and this upload have signals
  worker_ld_blocks <- unique(study_extractions$ld_block)
  compare_views <- lapply(compare_guids, function(compare_guid) {
    compare_ld_blocks <- character(0)
    if (nrow(all_finemapped_studies) > 0) {
      compare_ld_blocks <- all_finemapped_studies |>
        dplyr::filter(study == compare_guid & ld_block %in% worker_ld_blocks) |>
        dplyr::distinct(ld_block) |>
        dplyr::pull(ld_block)
    }
    compare_view <- select_results_for_guid(
      compare_guid,
      all_finemapped_studies,
      all_coloc_clustered_results,
      all_coloc_pairwise_results,
      ld_blocks = compare_ld_blocks
    )
    compare_view$ld_blocks <- compare_ld_blocks
    return(compare_view)
  })

  compare_clustered_snps <- unlist(lapply(compare_views, function(view) view$coloc_clustered_results$snp))

  # One row per study in each rare result group, as compare_rare writes one row per group
  compare_rare_results_files <- Filter(
    function(file) file.exists(file),
    file.path(ld_block_dirs, ld_block_file_basenames()$compare_rare_results)
  )
  rare_results <- data.frame()
  if (length(compare_rare_results_files) > 0) {
    rare_results <- lapply(compare_rare_results_files, function(file) {
      return(data.table::fread(file, showProgress = FALSE, colClasses = "character"))
    }) |>
      data.table::rbindlist(fill = TRUE) |>
      dplyr::mutate(rare_result_group_id = seq_len(dplyr::n())) |>
      tidyr::separate_rows(traits, min_ps, genes, files, sep = ", ") |>
      dplyr::transmute(
        rare_result_group_id,
        unique_study_id = trimws(traits),
        study = sub("_[^_]+_[^_]+_[^_]+$", "", unique_study_id), # drops the {ancestry}_{chr}_{bp} file prefix
        snp = trimws(candidate_snp),
        ld_block,
        min_p = as.numeric(min_ps),
        gene = dplyr::na_if(trimws(genes), "NA"),
        file = dplyr::na_if(trimws(files), "NA")
      )
  }

  # Filtered while streaming: reading all ~13M annotations took over a minute and 3GB of RAM on every upload.
  # The snp column is found by name, as its position differs between versions of the file, and "snp" keeps the header
  snps_to_annotate <- unique(c(
    "snp", all_snps_in_ld_blocks, coloc_clustered_results$snp, compare_clustered_snps, rare_results$snp
  ))
  snps_to_annotate_file <- tempfile(fileext = ".txt")
  writeLines(snps_to_annotate, snps_to_annotate_file)
  awk_program <- paste(
    "NR == FNR {ids[$1]; next}",
    "FNR == 1 {for (i = 1; i <= NF; i++) if ($i == \"snp\") snp_column = i}",
    "$snp_column in ids"
  )
  variant_annotations <- data.table::fread(
    cmd = paste(
      "zcat", shQuote(file.path(variant_annotation_dir, "vep_annotations_hg38.tsv.gz")),
      "| awk -F '\\t'", shQuote(awk_program), shQuote(snps_to_annotate_file), "-"
    ),
    select = c("snp", "rsid", "display_snp", "flipped"),
    showProgress = FALSE,
    colClasses = list(character = c("snp", "rsid", "display_snp"))
  )
  unlink(snps_to_annotate_file)

  # Rare results at variants without an annotation can't be shown, as in the main pipeline's create_db
  if (nrow(rare_results) > 0) {
    rare_results <- dplyr::filter(rare_results, snp %in% variant_annotations$snp)
  }
  vroom::vroom_write(
    dplyr::select(rare_results, dplyr::any_of(c(
      "rare_result_group_id", "unique_study_id", "study", "snp", "ld_block", "min_p", "gene"
    ))),
    compiled_rare_results_file
  )

  if (nrow(study_extractions) > 0) {
    study_extractions <- merge(study_extractions, variant_annotations, by = "snp", all.x = TRUE)
  }

  study_extractions <- study_extractions |>
    dplyr::select(dplyr::any_of(c(
      "study", "unique_study_id", "snp", "chr", "bp", "min_p", "ld_block", "file", "file_with_lbfs"
    )))

  # A compared upload only has a stored rare extraction where its own run found a rare group, so its rows here are sent
  # in its compare update. The API needs them to resolve its rare results.
  rare_study_extractions <- data.frame()
  if (nrow(rare_results) > 0) {
    rare_study_extractions <- rare_results |>
      dplyr::filter(study %in% paste0(view_guids, "-rare")) |>
      dplyr::distinct(unique_study_id, .keep_all = TRUE) |>
      dplyr::transmute(
        study,
        unique_study_id,
        snp,
        chr = sub(":.*", "", snp),
        bp = as.numeric(sub(".*:(\\d+)_.*", "\\1", snp)),
        min_p,
        ld_block,
        file,
        file_with_lbfs = NA_character_
      )
    study_extractions <- dplyr::bind_rows(
      study_extractions,
      dplyr::filter(rare_study_extractions, study == paste0(gwas_info$metadata$guid, "-rare"))
    )
  }
  vroom::vroom_write(study_extractions, compiled_study_extractions_file)

  vroom::vroom_write(coloc_pairwise_results, compiled_coloc_pairwise_results_file)

  concatenate_file_with_lbfs(gwas_info, study_extractions)

  associations <- find_associations_for_coloc_clustered_snps(
    gwas_info,
    coloc_clustered_results,
    all_finemapped_studies,
    variant_annotations
  )
  rare_associations <- find_associations_for_rare_results(gwas_info, rare_results, compare_guids, variant_annotations)
  associations <- dplyr::bind_rows(associations, rare_associations) |>
    dplyr::distinct(study_name, snp, .keep_all = TRUE)

  vroom::vroom_write(associations, compiled_associations_file)

  compare_updates <- lapply(seq_along(compare_guids), function(i) {
    compare_view <- compare_views[[i]]
    compare_associations <- find_associations_for_coloc_clustered_snps(
      gwas_info,
      compare_view$coloc_clustered_results,
      all_finemapped_studies,
      variant_annotations
    )
    compare_rare_results <- data.frame()
    compare_rare_extractions <- data.frame()
    if (nrow(rare_results) > 0) {
      compare_rare_study <- paste0(compare_guids[i], "-rare")
      compare_rare_extractions <- dplyr::filter(rare_study_extractions, study == compare_rare_study)
      compare_rare_groups <- rare_results$rare_result_group_id[rare_results$study == compare_rare_study]
      compare_rare_results <- rare_results |>
        dplyr::filter(rare_result_group_id %in% compare_rare_groups) |>
        dplyr::select(rare_result_group_id, unique_study_id, study, snp, ld_block, min_p, gene)
    }
    return(list(
      guid = compare_guids[i],
      ld_blocks = I(compare_view$ld_blocks),
      coloc_pairs = compare_view$coloc_pairwise_results,
      coloc_groups = compare_view$coloc_clustered_results,
      study_extractions = compare_rare_extractions,
      associations = compare_associations,
      rare_results = compare_rare_results
    ))
  })
  jsonlite::write_json(
    compare_updates,
    compiled_compare_updates_file,
    auto_unbox = TRUE,
    na = "null",
    digits = NA
  )

  return(list(
    coloc_pairwise_results = coloc_pairwise_results,
    study_extractions = study_extractions,
    coloc_clustered_results = coloc_clustered_results,
    associations = associations,
    rare_results = rare_results,
    compare_updates = compare_updates
  ))
}

#' Read a gzipped TSV through zcat
#'
#' fread() decompresses .gz files in R, which is ~3 times slower for the thousands of small files read here.
#'
#' @param file The gzipped file to read.
#' @param ... Arguments passed on to fread().
#' @return A data.table.
fread_gz <- function(file, ...) {
  return(data.table::fread(cmd = paste("zcat", shQuote(file)), showProgress = FALSE, ...))
}

#' Select one upload's view of this run's coloc results
#'
#' Used for this upload and for each upload it is compared with, so all of them see the same groups and pairs.
#'
#' @param guid The upload GUID whose view to select.
#' @param all_finemapped_studies All finemapped studies loaded for this run.
#' @param all_coloc_clustered_results Unfiltered clustered results from this run's LD blocks.
#' @param all_coloc_pairwise_results Pairwise results from this run's LD blocks (with study_a/study_b columns).
#' @param ld_blocks Optional LD blocks to restrict the view to.
#' @return A list with coloc_clustered_results and coloc_pairwise_results.
select_results_for_guid <- function(
  guid,
  all_finemapped_studies,
  all_coloc_clustered_results,
  all_coloc_pairwise_results,
  ld_blocks = NULL
) {
  coloc_clustered_results <- data.table::data.table()
  if (nrow(all_coloc_clustered_results) > 0 && nrow(all_finemapped_studies) > 0) {
    guid_unique_study_ids <- all_finemapped_studies |>
      dplyr::filter(study == guid) |>
      dplyr::pull(unique_study_id)
    components_with_guid <- all_coloc_clustered_results |>
      dplyr::filter(unique_study_id %in% guid_unique_study_ids) |>
      dplyr::distinct(ld_block, component)
    if (!is.null(ld_blocks)) {
      components_with_guid <- components_with_guid |> dplyr::filter(ld_block %in% ld_blocks)
    }
    coloc_clustered_results <- all_coloc_clustered_results |>
      dplyr::inner_join(components_with_guid, by = c("ld_block", "component")) |>
      dplyr::group_by(ld_block, component) |>
      dplyr::mutate(coloc_group_id = dplyr::cur_group_id()) |>
      dplyr::ungroup() |>
      dplyr::arrange(coloc_group_id) |>
      dplyr::select(unique_study_id, coloc_group_id, snp, ld_block, h4_connectedness, h3_connectedness) |>
      data.table::as.data.table()
  }

  coloc_pairwise_results <- data.table::data.table()
  if (nrow(all_coloc_pairwise_results) > 0) {
    coloc_pairwise_results <- all_coloc_pairwise_results |>
      dplyr::filter(study_a == guid | study_b == guid)
    if (!is.null(ld_blocks)) {
      coloc_pairwise_results <- coloc_pairwise_results |> dplyr::filter(ld_block %in% ld_blocks)
    }
    coloc_pairwise_results <- coloc_pairwise_results |>
      dplyr::distinct(unique_study_a, unique_study_b, .keep_all = TRUE) |>
      dplyr::select(
        unique_study_id_a = unique_study_a,
        unique_study_id_b = unique_study_b,
        h3 = PP.H3.abf,
        h4 = PP.H4.abf,
        ld_block,
        false_positive,
        false_negative,
        ignore
      ) |>
      data.table::as.data.table()
  }

  return(list(
    coloc_clustered_results = coloc_clustered_results,
    coloc_pairwise_results = coloc_pairwise_results
  ))
}

#' Find associations for coloc clustered SNPs
#'
#' This function finds the associations for the coloc clustered SNPs.
#'
#' @param gwas_info A list containing the GWAS information.
#' @param coloc_clustered_results A data frame containing the coloc clustered results.
#' @param all_finemapped_studies A data frame containing the all finemapped studies.
#' @param variant_annotations A data frame containing the SNP annotations.
#' @return A data frame containing the associations.
find_associations_for_coloc_clustered_snps <- function(
  gwas_info,
  coloc_clustered_results,
  all_finemapped_studies,
  variant_annotations
) {
  flog.info(paste(gwas_info$metadata$guid, "Finding associations for coloc clustered SNPs"))
  if (nrow(coloc_clustered_results) == 0 || nrow(all_finemapped_studies) == 0) {
    return(data.frame())
  }

  finemapped_studies <- all_finemapped_studies |>
    dplyr::select(unique_study_id, study, file, ld_block) |>
    dplyr::filter(unique_study_id %in% coloc_clustered_results$unique_study_id)

  coloc_snps <- coloc_clustered_results |>
    dplyr::filter(unique_study_id %in% finemapped_studies$unique_study_id) |>
    dplyr::select(unique_study_id, snp, ld_block)

  if (nrow(coloc_snps) == 0 || nrow(finemapped_studies) == 0) {
    return(data.frame())
  }

  coloc_snps_with_files <- coloc_snps |>
    dplyr::left_join(finemapped_studies, by = c("unique_study_id", "ld_block"))

  files_to_read <- coloc_snps_with_files |>
    dplyr::group_by(file) |>
    dplyr::group_split()

  snp_mapping <- data.table::as.data.table(
    dplyr::distinct(coloc_snps_with_files, snp, study)
  )
  data.table::setkey(snp_mapping, snp)

  process_one_assoc_file <- function(file_group) {
    file_path <- file_group$file[1]
    study_for_file <- file_group$study[1]
    target_snps <- unique(file_group$snp)

    if (!grepl("^/", file_path) && !grepl("^study", file_path)) {
      file_path <- file.path(data_dir, file_path)
    } else if (grepl("^study", file_path)) {
      file_path <- file.path(data_dir, file_path)
    }

    if (!file.exists(file_path)) {
      return(NULL)
    }

    avail_cols <- unlist(strsplit(readLines(file_path, n = 1), "\t"))
    required <- c("SNP", "BETA", "SE", "EAF")
    if (!all(required %in% avail_cols)) {
      return(NULL)
    }
    cols_to_read <- c(required, if ("IMPUTED" %in% avail_cols) "IMPUTED")

    gwas <- fread_gz(file_path, select = cols_to_read, nThread = 1)

    gwas <- gwas[SNP %in% target_snps]
    if (nrow(gwas) == 0) {
      return(NULL)
    }

    gwas[, p := beta_se_to_p(BETA, SE)]
    if (!"IMPUTED" %in% colnames(gwas)) gwas[, IMPUTED := FALSE]
    gwas[is.na(IMPUTED), IMPUTED := FALSE]
    snp_mapping_this_study <- snp_mapping[study == study_for_file]
    gwas <- gwas[snp_mapping_this_study, on = c(SNP = "snp"), nomatch = 0]

    if (nrow(gwas) == 0) {
      return(NULL)
    }
    return(gwas[, .(SNP, study, BETA, SE, p, EAF, IMPUTED)])
  }

  assoc_chunks <- parallel::mclapply(
    files_to_read,
    process_one_assoc_file,
    mc.cores = parallel_block_processing
  )
  valid_chunks <- Filter(Negate(is.null), assoc_chunks)
  if (length(valid_chunks) == 0) {
    return(data.frame())
  }
  associations <- data.table::rbindlist(valid_chunks)

  if (nrow(associations) == 0) {
    return(data.frame())
  }

  # Match the main pipeline (create_db_from_results.R): report effects on the non-reference allele
  flipped_snps <- variant_annotations |>
    dplyr::filter(flipped) |>
    dplyr::pull(snp)
  associations <- flip_alleles(associations, associations$SNP %in% flipped_snps)

  # Prefer non-NA effect estimates when deduplicating (unique keeps first row)
  data.table::setorder(associations, study, SNP, BETA, p)
  associations <- unique(associations[, .(
    snp = SNP,
    study_name = study,
    beta = BETA,
    se = SE,
    p,
    eaf = EAF,
    imputed = IMPUTED
  )], by = c("study_name", "snp"))

  associations[is.na(imputed), imputed := FALSE]
  associations <- associations[
    !is.na(beta) & !is.na(se) & !is.na(p) & !is.na(eaf) &
      is.finite(beta) & is.finite(se) & is.finite(p) & is.finite(eaf)
  ]

  flog.info(paste(
    gwas_info$metadata$guid,
    "Extracted",
    nrow(associations),
    "associations for coloc clustered SNPs"
  ))
  return(as.data.frame(associations))
}

#' Find associations for rare result variants
#'
#' The upload's values come from its rare half's standardised files, and the GP map's from the synced
#' rare_significant_variants files. Compared uploads' rare halves get no associations here.
#'
#' @param gwas_info A list containing the GWAS information.
#' @param rare_results Rare results, one row per study in each group.
#' @param compare_guids GUIDs of the uploads this upload is compared with.
#' @param variant_annotations A data frame containing the SNP annotations.
#' @return A data frame containing the associations.
find_associations_for_rare_results <- function(gwas_info, rare_results, compare_guids, variant_annotations) {
  if (nrow(rare_results) == 0) {
    return(data.frame())
  }
  upload_rare_study <- paste0(gwas_info$metadata$guid, "-rare")

  upload_rows <- dplyr::filter(rare_results, study == upload_rare_study)
  upload_associations <- lapply(unique(upload_rows$file), function(file) {
    gwas <- data.table::fread(file, select = c("SNP", "BETA", "SE", "P", "EAF"), showProgress = FALSE)
    gwas <- gwas[SNP %in% upload_rows$snp[upload_rows$file == file]]
    gwas[, study := upload_rare_study]
    return(gwas)
  })

  gp_map_rows <- dplyr::filter(rare_results, !study %in% c(upload_rare_study, paste0(compare_guids, "-rare")))
  gp_map_associations <- lapply(unique(gp_map_rows$ld_block), function(ld_block) {
    rare_significant_variants_file <- main_pipeline_ld_block_file_paths(ld_block)$rare_significant_variants
    if (!file.exists(rare_significant_variants_file)) {
      return(NULL)
    }
    block_rows <- gp_map_rows[gp_map_rows$ld_block == ld_block, ]
    gwas <- fread_gz(rare_significant_variants_file, select = c("study", "SNP", "BETA", "SE", "P", "EAF"))
    return(gwas[paste(study, SNP) %in% paste(block_rows$study, block_rows$snp)])
  })

  associations <- data.table::rbindlist(c(upload_associations, gp_map_associations), use.names = TRUE)
  if (nrow(associations) == 0) {
    return(data.frame())
  }

  # Match the main pipeline (create_db_from_results.R): report effects on the non-reference allele
  flipped_snps <- variant_annotations |>
    dplyr::filter(flipped) |>
    dplyr::pull(snp)
  associations <- flip_alleles(associations, associations$SNP %in% flipped_snps)

  associations <- unique(associations[, .(
    snp = SNP,
    study_name = study,
    beta = BETA,
    se = SE,
    p = P,
    eaf = EAF,
    imputed = FALSE
  )], by = c("study_name", "snp"))
  associations <- associations[
    !is.na(beta) & !is.na(se) & !is.na(p) & !is.na(eaf) &
      is.finite(beta) & is.finite(se) & is.finite(p) & is.finite(eaf)
  ]
  flog.info(paste(gwas_info$metadata$guid, "Extracted", nrow(associations), "associations for rare results"))
  return(as.data.frame(associations))
}

#' Concatenate file with LBFs
#'
#' This function concatenates the file with LBFs and writes to the extracted_study_dir directory.
#'
#' @param gwas_info A list containing the GWAS information.
#' @param study_extractions A data frame containing the study extractions.
#' @return NULL
concatenate_file_with_lbfs <- function(gwas_info, study_extractions) {
  lbfs_concatenated_file <- glue::glue("{extracted_study_dir}/gwas_with_lbfs.tsv.gz")
  lbfs_headers <- c("SNP", "CHR", "BP", "EA", "OA", "EAF", "Z", "BETA", "SE", "P", "IMPUTED", "LBF_1")
  write_headers_only <- function(reason) {
    flog.warn(paste(gwas_info$metadata$guid, paste0(reason, "; writing headers-only gwas_with_lbfs.tsv.gz")))
    lbfs_conn <- gzfile(lbfs_concatenated_file)
    writeLines(paste(lbfs_headers, collapse = "\t"), lbfs_conn)
    close(lbfs_conn)
    return(invisible(NULL))
  }

  if (nrow(study_extractions) == 0) {
    write_headers_only("No study extractions found")
    return(NULL)
  }

  flog.info(paste(gwas_info$metadata$guid, "Concatenating file_with_lbfs files"))

  lbf_files <- unique(study_extractions$file_with_lbfs)
  lbf_files <- lbf_files[!is.na(lbf_files)]

  if (length(lbf_files) == 0) {
    write_headers_only("No file_with_lbfs paths found")
    return(NULL)
  }

  if (file.exists(lbfs_concatenated_file)) unlink(lbfs_concatenated_file)

  written_files <- 0
  for (i in seq_along(lbf_files)) {
    file_path <- lbf_files[i]
    if (!grepl("^/", file_path)) {
      file_path <- file.path(data_dir, file_path)
    }

    if (!file.exists(file_path)) {
      flog.warn(paste(gwas_info$metadata$guid, "Missing file_with_lbfs file:", file_path))
      next
    }

    dt <- fread_gz(file_path)
    if (nrow(dt) > 0) {
      data.table::fwrite(dt, lbfs_concatenated_file,
        append = TRUE,
        compress = "gzip", sep = "\t"
      )
      written_files <- written_files + 1
    }
  }

  if (written_files == 0 || !file.exists(lbfs_concatenated_file)) {
    write_headers_only("Failed to concatenate any file_with_lbfs files")
    return(NULL)
  }

  return(NULL)
}
