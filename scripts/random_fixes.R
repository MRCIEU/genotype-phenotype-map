source("../pipeline_steps/constants.R")
options(dplyr.width = Inf)

# One-off: collapse duplicate study_name rows in studies_processed.tsv.gz.
# Prefers non-NA coverage, then coverage == "sparse", then the last row
# (compile appends newer metadata after older rows).
dedupe_studies_processed <- function(
  studies_processed_file = glue::glue("{current_results_dir}/studies_processed.tsv.gz")
) {
  if (!file.exists(studies_processed_file)) {
    stop(glue::glue("File not found: {studies_processed_file}"))
  }

  studies_processed <- vroom::vroom(studies_processed_file, show_col_types = FALSE)
  n_before <- nrow(studies_processed)
  n_dup_studies <- sum(duplicated(studies_processed$study_name))

  if (n_dup_studies == 0) {
    message("No duplicate study_name rows found")
    return(invisible(studies_processed))
  }

  studies_processed <- studies_processed |>
    dplyr::mutate(.row = dplyr::row_number()) |>
    dplyr::arrange(
      study_name,
      is.na(coverage),
      coverage != "sparse",
      dplyr::desc(.row)
    ) |>
    dplyr::distinct(study_name, .keep_all = TRUE) |>
    dplyr::arrange(.row) |>
    dplyr::select(-.row)

  message(glue::glue(
    "Removed {n_before - nrow(studies_processed)} duplicate rows ",
    "({n_dup_studies} duplicate study_name occurrences); ",
    "{nrow(studies_processed)} studies remain"
  ))
  vroom::vroom_write(studies_processed, studies_processed_file)
  return(invisible(studies_processed))
}

coloc_pairwise_result_columns <- c(
  "unique_study_a", "study_a", "unique_study_b", "study_b", "bp_distance",
  "ignore", "nsnps", "hit1", "hit2",
  "PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf",
  "idx1", "idx2", "h4", "ld_block", "false_positive", "false_negative"
)

# Drop unused columns (e.g. dynamic_p*) from per-block coloc_pairwise_results files.
trim_coloc_pairwise_columns <- function(mc.cores = 30) {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]

  parallel::mclapply(ld_info$block, mc.cores = mc.cores, function(block) {
    coloc_pairs_file <- glue::glue("{ld_block_data_dir}/{block}/coloc_pairwise_results.tsv.gz")
    if (!file.exists(coloc_pairs_file)) {
      return(invisible(NULL))
    }

    coloc_pairs <- vroom::vroom(coloc_pairs_file, delim = "\t", show_col_types = FALSE)
    keep_cols <- intersect(coloc_pairwise_result_columns, colnames(coloc_pairs))
    drop_cols <- setdiff(colnames(coloc_pairs), coloc_pairwise_result_columns)

    if (length(drop_cols) == 0 && identical(colnames(coloc_pairs), keep_cols)) {
      return(invisible(NULL))
    }

    if (length(drop_cols) > 0) {
      message(glue::glue("{block}: dropping {paste(drop_cols, collapse = ', ')}"))
    } else {
      message(glue::glue("{block}: reordering columns"))
    }
    coloc_pairs <- dplyr::select(coloc_pairs, dplyr::all_of(keep_cols))
    vroom::vroom_write(coloc_pairs, coloc_pairs_file)
    return(invisible(NULL))
  })

  return(invisible(NULL))
}

# Diagnose why multi-file vroom(coloc_pairwise) fails even when per-file types look fine.
diagnose_coloc_pairwise_column_types <- function(n_max = 1000) {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]

  files <- file.path(ld_info$ld_block_data, "coloc_pairwise_results.tsv.gz")
  files <- files[file.exists(files)]
  message(glue::glue("Checking {length(files)} coloc_pairwise files"))

  type_rows <- lapply(files, function(f) {
    d <- vroom::vroom(f, delim = "\t", n_max = n_max, show_col_types = FALSE)
    return(data.frame(
      file = f,
      column = names(d),
      typeof = vapply(d, typeof, character(1)),
      class = vapply(d, function(x) return(class(x)[1]), character(1)),
      nrow = nrow(d),
      stringsAsFactors = FALSE
    ))
  })
  types <- dplyr::bind_rows(type_rows)

  message("\nPer-file guessed types (collapsed):")
  print(
    types |>
      dplyr::group_by(column) |>
      dplyr::summarise(
        n_typeof = dplyr::n_distinct(typeof),
        typeofs = paste(sort(unique(typeof)), collapse = ", "),
        classes = paste(sort(unique(class)), collapse = ", "),
        .groups = "drop"
      )
  )

  mismatched <- types |>
    dplyr::group_by(column) |>
    dplyr::summarise(
      n_typeof = dplyr::n_distinct(typeof),
      typeofs = paste(sort(unique(typeof)), collapse = ", "),
      classes = paste(sort(unique(class)), collapse = ", "),
      .groups = "drop"
    ) |>
    dplyr::filter(n_typeof > 1)

  if (nrow(mismatched) == 0) {
    message("\nNo columns with mixed typeof across single-file reads")
  } else {
    message("\nColumns with mixed typeof across files:")
    print(mismatched)
    for (col in mismatched$column) {
      message(glue::glue("\n{col}:"))
      print(types |> dplyr::filter(column == col) |> dplyr::count(typeof, class))
    }
  }

  empty_files <- types |>
    dplyr::distinct(file, nrow) |>
    dplyr::filter(nrow == 0)
  message(glue::glue("\nFiles with 0 rows in first {n_max} sampled rows: {nrow(empty_files)}"))

  try_read <- function(label, expr) {
    message(glue::glue("\nTrying {label} ..."))
    err <- tryCatch(
      {
        force(expr)
        message(glue::glue("  OK"))
        return(NULL)
      },
      error = function(e) {
        message(glue::glue("  FAILED: {conditionMessage(e)}"))
        return(conditionMessage(e))
      }
    )
    return(err)
  }

  results <- list(
    types = types,
    mismatched = mismatched,
    empty_files = empty_files$file,
    multi_guess = try_read(
      "vroom(files) with type guessing",
      vroom::vroom(files, delim = "\t", show_col_types = FALSE)
    ),
    multi_typed = try_read(
      "vroom(files) with coloc_pairwise_results_column_types",
      vroom::vroom(
        files,
        delim = "\t",
        show_col_types = FALSE,
        col_types = coloc_pairwise_results_column_types
      )
    ),
    lapply_bind = try_read(
      "lapply + bind_rows with coloc_pairwise_results_column_types",
      lapply(files, function(f) {
        return(vroom::vroom(
          f,
          delim = "\t",
          show_col_types = FALSE,
          col_types = coloc_pairwise_results_column_types
        ))
      }) |> dplyr::bind_rows()
    )
  )

  # If multi-file fails but per-file types look fine, find a minimal failing pair.
  if (!is.null(results$multi_guess) || !is.null(results$multi_typed)) {
    message("\nSearching for a minimal file pair that fails multi-file vroom...")
    failing_pair <- NULL
    for (i in 2:min(length(files), 50)) {
      err <- tryCatch(
        {
          vroom::vroom(files[c(1, i)], delim = "\t", show_col_types = FALSE)
          return(NULL)
        },
        error = function(e) return(conditionMessage(e))
      )
      if (!is.null(err)) {
        failing_pair <- files[c(1, i)]
        message(glue::glue("  Fail with files[1] + files[{i}]: {err}"))
        message(glue::glue("  A: {failing_pair[1]}"))
        message(glue::glue("  B: {failing_pair[2]}"))
        for (f in failing_pair) {
          d <- vroom::vroom(f, delim = "\t", n_max = n_max, show_col_types = FALSE)
          message(glue::glue(
            "  {basename(dirname(f))}: ",
            paste(sprintf("%s=%s", names(d), vapply(d, typeof, character(1))), collapse = ", ")
          ))
        }
        break
      }
    }
    if (is.null(failing_pair)) {
      message("  No failing pair found in first 50 files vs files[1]; failure may need a larger set")
    }
    results$failing_pair <- failing_pair
  }

  return(invisible(results))
}

move_coloc_pairs_files <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  blocks <- ld_info$block
  for (block in blocks) {
    print(block)
    coloc_pairs_file <- glue::glue("{ld_block_data_dir}/{block}/coloc_pairwise_results_p12.tsv.gz")
    if (!file.exists(coloc_pairs_file)) {
      next
    }
    file.rename(coloc_pairs_file, glue::glue("{ld_block_data_dir}/{block}/coloc_pairwise_results_p12_1e-5.tsv.gz"))
  }
  return(invisible(NULL))
}

new_coloc_pairs_files <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]

  parallel::mclapply(ld_info$block, mc.cores = 70, function(block) {
    print(block)
    coloc_pairs_file <- glue::glue("{ld_block_data_dir}/{block}/coloc_pairwise_results.tsv.gz")
    if (!file.exists(coloc_pairs_file)) {
      return(invisible(NULL))
    }
    coloc_pairs <- vroom::vroom(coloc_pairs_file, show_col_types = F) |>
      dplyr::filter(h4 < 0.6)
    vroom::vroom_write(coloc_pairs, glue::glue("{ld_block_data_dir}/{block}/coloc_pairwise_results_p12.tsv.gz"))
    return(invisible(NULL))
  })
  return(invisible(NULL))
}

update_files_with_lbfs <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  blocks <- ld_info$block

  parallel::mclapply(blocks, mc.cores = 30, function(block) {
    tryCatch(
      {
        finemapped_studies <- vroom::vroom(
          glue::glue("{ld_block_data_dir}/{block}/finemapped_studies.tsv"),
          show_col_types = F
        ) |>
          dplyr::filter(file.info(file_with_lbfs)$mtime < "2025-11-03")

        imputed_studies <- vroom::vroom(
          glue::glue("{ld_block_data_dir}/{block}/imputed_studies.tsv"),
          show_col_types = F
        )
        studies_to_update <- unique(finemapped_studies$study)

        safe_lapply(studies_to_update, function(imputed_study) {
          this_imputed_study <- dplyr::filter(imputed_studies, study == imputed_study)
          if (nrow(this_imputed_study) != 1) stop(glue::glue("Imputed study not found: {imputed_study} in {block}"))
          print(glue::glue("Updating {this_imputed_study$file}"))
          if (file.info(this_imputed_study$file)$size == 0) {
            return()
          }
          imputed_gwas_with_lbfs <- vroom::vroom(this_imputed_study$file,
            show_col_types = F,
            col_select = c("SNP", "CHR", "BP", "EA", "OA", "EAF", "Z", "BETA", "SE", "P")
          )
          if (!"IMPUTED" %in% colnames(imputed_gwas_with_lbfs)) {
            imputed_gwas_with_lbfs$IMPUTED <- FALSE
          }
          original_nrow <- nrow(imputed_gwas_with_lbfs)

          finemapped_for_study <- dplyr::filter(finemapped_studies, study == imputed_study)
          file_with_lbf_name <- finemapped_for_study$file_with_lbfs[1]
          for (i in seq_len(nrow(finemapped_for_study))) {
            this_finemap_study <- finemapped_for_study[i, ]
            finemap_number <- as.numeric(stringr::str_extract(this_finemap_study$unique_study_id, "(?<=_)\\d+$"))
            lbf_column_name <- glue::glue("LBF_{finemap_number}")
            finemapped_gwas <- vroom::vroom(this_finemap_study$file, show_col_types = F) |>
              dplyr::select(SNP, LBF)
            imputed_gwas_with_lbfs <- dplyr::left_join(imputed_gwas_with_lbfs, finemapped_gwas, by = "SNP") |>
              dplyr::rename(!!lbf_column_name := LBF)
          }
          if (
              any(
                is.na(imputed_gwas_with_lbfs$SNP) |
                  is.na(imputed_gwas_with_lbfs$BETA) |
                  is.na(imputed_gwas_with_lbfs$SE)
              ) | nrow(imputed_gwas_with_lbfs) != original_nrow) {
            stop(glue::glue("Missing SNP, BETA, or SE in {file_with_lbf_name} for {imputed_study} in {block}"))
          }
          vroom::vroom_write(imputed_gwas_with_lbfs, file_with_lbf_name)
          return()
        })
        return(invisible(NULL))
      },
      error = function(e) {
        print(glue::glue("Error in {block}: {e}"))
        stop(glue::glue("Error in {block}: {e}"))
      }
    )
    return(invisible(NULL))
  })
  return()
}


#' Recreate _with_lbf.tsv.gz file from imputed and finemapped files.
#' Use this to fix empty or corrupted file_with_lbfs.
#'
#' @param imputed_file Path to imputed GWAS file (e.g. imputed/ancestry_chr_bp.tsv.gz)
#' @param finemapped_files Vector of paths to finemapped GWAS files (block_1.tsv.gz, block_2.tsv.gz, ...).
#'   Each file must have SNP and LBF columns. Order determines LBF_1, LBF_2, etc.
#' @param output_file Path to write the _with_lbf.tsv.gz file
#' @return Invisibly, the path to the written file
recreate_file_with_lbfs <- function(imputed_file, finemapped_files, output_file) {
  resolve_path <- function(path) {
    if (file.exists(path)) {
      return(path)
    }
    full_path <- file.path(data_dir, sub("^/", "", path))
    if (file.exists(full_path)) {
      return(full_path)
    }
    return(path)
  }

  imputed_path <- resolve_path(imputed_file)
  if (!file.exists(imputed_path)) {
    stop(glue::glue("Imputed file not found: {imputed_file}"))
  }

  base_cols <- c("SNP", "CHR", "BP", "EA", "OA", "EAF", "Z", "BETA", "SE", "P", "IMPUTED")
  imputed_gwas <- vroom::vroom(imputed_path, show_col_types = FALSE) |>
    dplyr::select(dplyr::any_of(base_cols))

  if (!"IMPUTED" %in% colnames(imputed_gwas)) {
    imputed_gwas$IMPUTED <- FALSE
  }
  if (!"Z" %in% colnames(imputed_gwas) && all(c("BETA", "SE") %in% colnames(imputed_gwas))) {
    imputed_gwas$Z <- imputed_gwas$BETA / replace(imputed_gwas$SE, imputed_gwas$SE == 0, 0.00001)
  }

  for (i in seq_along(finemapped_files)) {
    finemap_path <- resolve_path(finemapped_files[i])
    if (!file.exists(finemap_path)) {
      stop(glue::glue("Finemapped file not found: {finemapped_files[i]}"))
    }
    lbf_col_name <- glue::glue("LBF_{i}")
    finemapped_gwas <- vroom::vroom(finemap_path, show_col_types = FALSE) |>
      dplyr::select(SNP, LBF)
    imputed_gwas <- imputed_gwas |>
      dplyr::left_join(finemapped_gwas, by = "SNP") |>
      dplyr::rename(!!lbf_col_name := LBF)
  }

  imputed_gwas <- imputed_gwas |>
    dplyr::filter(!is.na(CHR) & !is.na(BP) & !is.na(EA) & !is.na(OA) & !is.na(EAF))

  if (any(is.na(imputed_gwas$SNP) | is.na(imputed_gwas$BETA) | is.na(imputed_gwas$SE))) {
    stop(glue::glue("Missing SNP, BETA, or SE in output for {output_file}"))
  }

  vroom::vroom_write(imputed_gwas, output_file)
  message(glue::glue("Wrote {nrow(imputed_gwas)} rows to {output_file}"))
  return(invisible(output_file))
}

#' Populate BETA column in finemapped summary stats files from file_with_lbfs.
#' The 'file' in finemapped_studies.tsv is a tsv of summary stats that may lack BETA;
#' this function adds BETA from the corresponding file_with_lbfs for each SNP and saves.
populate_beta_in_finemapped_files <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  blocks <- ld_info$block
  blocks <- c("EUR/9/28885932-31590323", "EUR/12/99424032-103736758")

  resolve_path <- function(path) {
    if (file.exists(path)) {
      return(path)
    }
    full_path <- file.path(data_dir, sub("^/", "", path))
    if (file.exists(full_path)) {
      return(full_path)
    }
    return(path)
  }

  parallel::mclapply(blocks, mc.cores = 30, function(block) {
    tryCatch(
      {
        finemapped_studies <- vroom::vroom(
          glue::glue("{ld_block_data_dir}/{block}/finemapped_studies.tsv"),
          show_col_types = F
        )
        message(glue::glue("Processing {nrow(finemapped_studies)} finemapped studies in {block}"))

        for (i in seq_len(nrow(finemapped_studies))) {
          row <- finemapped_studies[i, ]
          if (is.na(row$file_with_lbfs) || is.na(row$file)) next
          file_path <- resolve_path(row$file)
          file_with_lbfs_path <- resolve_path(row$file_with_lbfs)

          if (!file.exists(file_path) || !file.exists(file_with_lbfs_path)) {
            message(glue::glue("Skipping {row$unique_study_id}: file or file_with_lbfs not found"))
            next
          }

          finemapped_gwas <- vroom::vroom(file_path, show_col_types = F)
          if ("BETA" %in% colnames(finemapped_gwas)) {
            next
          }
          print(glue::glue("Updating {row$unique_study_id} in {block}"))

          lbfs_gwas <- vroom::vroom(
            file_with_lbfs_path,
            show_col_types = F,
            col_select = c("SNP", "BETA")
          )

          all_columns <- c("SNP", "CHR", "BP", "BETA", "SE", "EAF", "IMPUTED", "LBF")
          finemapped_gwas <- finemapped_gwas |>
            dplyr::left_join(lbfs_gwas, by = "SNP") |>
            dplyr::select(dplyr::any_of(all_columns), dplyr::everything())

          vroom::vroom_write(finemapped_gwas, file_path)
        }
        return(invisible(NULL))
      },
      error = function(e) {
        message(glue::glue("Error in {block}: {e$message}"))
        return(invisible(NULL))
      }
    )
    return(invisible(NULL))
  })
  return()
}

fix_missing_bp_values <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  blocks <- ld_info$block

  block <- "EUR/6/31282730-32518958"
  imputed_snps_to_remove <- vroom::vroom(
    glue::glue("{ld_block_data_dir}/{block}/imputation_snps_to_remove.tsv"),
    show_col_types = F
  ) |>
    dplyr::filter(!is.na(bps_to_remove))
  finemapped_snps_to_remove <- vroom::vroom(
    glue::glue("{ld_block_data_dir}/{block}/problematic_finemapped_snps.tsv"),
    show_col_types = F
  )
  orig_finemap <- vroom::vroom("../orig_finemapped_studies.tsv", show_col_types = F) |>
    dplyr::mutate(coverage = dplyr::case_when(
      grepl("godmc", study) ~ coverage_types$sparse,
      TRUE ~ coverage_types$dense
    ))
  current_finemap <- vroom::vroom(glue::glue("{ld_block_data_dir}/{block}/finemapped_studies.tsv"), show_col_types = F)
  updated_finemap <- current_finemap
  updated_finemap$p_value_threshold <- 1.5e-4
  updated_finemap$bp <- stringr::str_extract(updated_finemap$snp, "(?<=:)\\d+(?=_)")
  # vroom::vroom_write(updated_finemap, glue::glue('{ld_block_data_dir}/{block}/better_finemapped_studies.tsv'))

  updated_bps <- which(updated_finemap$bp != current_finemap$bp)
  unique_studies_to_redo <- updated_finemap$unique_study_id[updated_bps]

  pairwise_results <- vroom::vroom(
    glue::glue("{ld_block_data_dir}/{block}/coloc_pairwise_results.tsv.gz"),
    show_col_types = F
  )
  filtered_pairwise_results <- dplyr::filter(
    pairwise_results,
    !unique_study_a %in% unique_studies_to_redo & !unique_study_b %in% unique_studies_to_redo
  )
  vroom::vroom_write(
    filtered_pairwise_results,
    glue::glue("{ld_block_data_dir}/{block}/coloc_pairwise_results_to_redo.tsv.gz")
  )
  return()
}

recreate_svg_files <- function() {
  source("../pipeline_steps/svg_helpers.R")
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")

  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]

  blocks <- ld_info$block
  # lapply(blocks, function(block) {
  parallel::mclapply(blocks, mc.cores = 30, function(block) {
    print(block)
    finemapped_studies <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/finemapped_studies.tsv"),
      show_col_types = F
    ) |>
      dplyr::mutate(coverage = dplyr::case_when(
        grepl("godmc", study) ~ coverage_types$sparse,
        TRUE ~ coverage_types$dense
      ))
    vroom::vroom_write(finemapped_studies, glue::glue("{ld_block_data_dir}/{block}/finemapped_studies.tsv"))

    imputed_snps_to_remove <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/imputation_snps_to_remove.tsv"),
      show_col_types = F
    ) |>
      dplyr::filter(!is.na(bps_to_remove))
    finemapped_snps_to_remove <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/problematic_finemapped_snps.tsv"),
      show_col_types = F
    )

    finemapped_studies <- dplyr::filter(
      finemapped_studies,
      study %in% imputed_snps_to_remove$study | unique_study_id %in% finemapped_snps_to_remove$unique_study_id
    )
    print(glue::glue("{nrow(finemapped_studies)} svgs to update"))

    lapply(seq_len(nrow(finemapped_studies)), function(i) {
      tryCatch(
        {
          study <- finemapped_studies[i, ]
          is_sparse <- study$coverage == coverage_types$sparse
          gwas <- vroom::vroom(study$file, show_col_types = F)
          create_svg_for_ld_block(gwas, study$study, study$svg_file, block, is_sparse)
        },
        error = function(e) {
          print(study)
          print(glue::glue("Error in {block}: {e}"))
          stop(glue::glue("Error in {block}: {e}"))
        }
      )
      return()
    })
    return()
  })
  return()
}

find_dodgy_ld_blocks <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  blocks <- ld_info$block
  lapply(blocks, function(block) {
    imputed_snps_to_remove <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/imputation_snps_to_remove.tsv"),
      show_col_types = F
    ) |>
      dplyr::filter(!is.na(bps_to_remove))
    imputed_studies <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/imputed_studies.tsv"),
      show_col_types = F
    ) |>
      dplyr::filter(study %in% imputed_snps_to_remove$study)

    for (i in seq_len(nrow(imputed_studies))) {
      this_study <- imputed_studies[i, ]
      snps_to_remove <- dplyr::filter(imputed_snps_to_remove, study == this_study$study)
      backup_study <- sub("/data/", "/backup/data/", this_study$file)
      backup_study_size <- as.numeric(system(glue::glue("zcat {backup_study} | wc -l"), intern = TRUE))
      study_size <- as.numeric(system(glue::glue("zcat {this_study$file} | wc -l"), intern = TRUE))
      if (backup_study_size - study_size > (length(snps_to_remove$bps_to_remove) * 2)) {
        print(glue::glue("{block}"))
        return()
      }
    }
    return()
  })
  return()
}

copy_over_studies_from_backup <- function(blocks) {
  lapply(blocks, function(block) {
    print(block)
    if (!file.exists(glue::glue("{ld_block_data_dir}/{block}/imputation_snps_to_remove.tsv"))) {
      return()
    }
    if (!file.exists(glue::glue("{ld_block_data_dir}/{block}/problematic_finemapped_snps.tsv"))) {
      return()
    }
    imputed_snps_to_remove <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/imputation_snps_to_remove.tsv"),
      show_col_types = F
    ) |>
      dplyr::filter(!is.na(bps_to_remove))
    finemapped_snps_to_remove <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/problematic_finemapped_snps.tsv"),
      show_col_types = F
    )

    imputed_studies <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/imputed_studies.tsv"),
      show_col_types = F
    ) |>
      dplyr::filter(study %in% unique(imputed_snps_to_remove$study))

    finemapped_studies <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/finemapped_studies.tsv"),
      show_col_types = F
    ) |>
      dplyr::filter(
        unique_study_id %in% finemapped_snps_to_remove$unique_study_id |
          study %in% imputed_snps_to_remove$study
      )

    message(
      "Copying over ",
      nrow(imputed_studies),
      " imputed studies and ",
      nrow(finemapped_studies),
      " finemapped studies from backup"
    )

    for (i in seq_len(nrow(imputed_studies))) {
      study <- imputed_studies[i, ]
      imputed_study_file <- study$file
      backup_study_imputed_file <- sub("/data/", "/backup/data/", imputed_study_file)
      if (!file.exists(backup_study_imputed_file)) {
        print(glue::glue("Backup file does not exist: {backup_study_imputed_file}"))
        next
      }
      file.copy(backup_study_imputed_file, imputed_study_file, overwrite = TRUE)
    }

    for (i in seq_len(nrow(finemapped_studies))) {
      study <- finemapped_studies[i, ]
      finemapped_study_file <- study$file
      backup_study_finemapped_file <- sub("/data/", "/backup/data/", finemapped_study_file)
      if (!file.exists(backup_study_finemapped_file)) {
        print(glue::glue("Backup file does not exist: {backup_study_finemapped_file}"))
        next
      }
      file.copy(backup_study_finemapped_file, finemapped_study_file, overwrite = TRUE)
    }
    return()
  })
  return()
}

remove_additional_unneeded_colocs_pairs <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  blocks <- tail(ld_info$block)
  blocks <- c("EUR/1/153358890-156424168")

  # parallel::mclapply(blocks, mc.cores = 30, function(block) {
  dont_print <- lapply(blocks, function(block) {
    print(block)
    finemapped_studies <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/finemapped_studies.tsv"),
      show_col_types = F
    )
    finemapped_studies_filtered <- dplyr::filter(finemapped_studies, min_p <= lowest_p_value_threshold)
    finemapped_studies_low_p <- dplyr::filter(finemapped_studies, min_p > lowest_p_value_threshold)
    print(head(dplyr::pull(finemapped_studies_low_p, unique_study_id), n = 30))
    print(
      glue::glue(
        "{nrow(finemapped_studies) - nrow(finemapped_studies_filtered)}",
        " / {nrow(finemapped_studies)} finemapped studies that are weak"
      )
    ) # nolint: line_length_linter.
    coloc_pairwise_results <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/coloc_pairwise_results.tsv.gz"),
      show_col_types = F
    )
    coloc_pairwise_results_filtered <- dplyr::filter(
      coloc_pairwise_results,
      unique_study_a %in% finemapped_studies_filtered$unique_study_id &
        unique_study_b %in% finemapped_studies_filtered$unique_study_id
    )
    if (nrow(coloc_pairwise_results_filtered) == nrow(coloc_pairwise_results)) {
      return()
    }
    print(glue::glue("Removing {nrow(coloc_pairwise_results) - nrow(coloc_pairwise_results_filtered)} coloc pairwise results out of {nrow(coloc_pairwise_results)}")) # nolint: line_length_linter.
    # vroom::vroom_write(coloc_pairwise_results, glue::glue('{ld_block_data_dir}/{block}/coloc_pairwise_results.tsv.gz')) # nolint: line_length_linter.
    return()
  })
  return()
}

remove_bad_studies_fix <- function() {
  source("../pipeline_steps/gwas_calculations.R")
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  blocks <- ld_info$block
  blocks <- c("EUR/3/172148025-174557918", "EUR/5/7023201-9205437", "EUR/2/227191954-229419238")

  dont_print <- parallel::mclapply(blocks, mc.cores = 30, function(block) {
    # dont_print <- lapply(blocks, function(block) {
    print(block)
    if (!file.exists(glue::glue("{ld_block_data_dir}/{block}/imputation_snps_to_remove.tsv"))) {
      return()
    }
    imputed_snps_to_remove <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/imputation_snps_to_remove.tsv"),
      show_col_types = F
    ) |>
      dplyr::filter(!is.na(bps_to_remove))
    finemapped_snps_to_remove <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/problematic_finemapped_snps.tsv"),
      show_col_types = F
    )

    really_bad_studies <- table(imputed_snps_to_remove$study)
    really_bad_studies <- names(really_bad_studies[really_bad_studies > 150])

    imputed_studies <- vroom::vroom(
      glue::glue("{ld_block_data_dir}/{block}/imputed_studies.tsv"),
      show_col_types = F
    ) |>
      dplyr::filter(study %in% really_bad_studies)

    print(glue::glue("Updating {nrow(imputed_studies)} imputed studies"))

    dont_print <- lapply(seq_len(nrow(imputed_studies)), function(i) {
      study <- imputed_studies[i, ]
      imputed_gwas <- vroom::vroom(study$file, show_col_types = F)
      if (!"IMPUTED" %in% colnames(imputed_gwas)) {
        print(glue::glue("Updating {study$file}"))
        imputed_gwas$IMPUTED <- FALSE
        vroom::vroom_write(imputed_gwas, study$file)
      }
      return()
    })
    return()
  })
  return()
}

cleanup_bad_snps <- function(block) {
  if (!file.exists(glue::glue("{ld_block_data_dir}/{block}/imputation_snps_to_remove_updated.tsv"))) {
    more_imputed_snps_to_remove <- data.frame()
  }
  if (!file.exists(glue::glue("{ld_block_data_dir}/{block}/imputation_snps_to_remove.tsv"))) {
    imputed_snps_to_remove <- data.frame()
  }

  imputed_snps_to_remove <- vroom::vroom(
    glue::glue("{ld_block_data_dir}/{block}/imputation_snps_to_remove.tsv"),
    show_col_types = F
  ) |>
    dplyr::filter(!is.na(bps_to_remove))
  more_imputed_snps_to_remove <- vroom::vroom(
    glue::glue("{ld_block_data_dir}/{block}/imputation_snps_to_remove_updated.tsv"),
    show_col_types = F
  ) |>
    dplyr::filter(!is.na(bps_to_remove))

  imputed_snps_to_remove <- dplyr::bind_rows(imputed_snps_to_remove, more_imputed_snps_to_remove)

  unique_altered_studies <- unique(imputed_snps_to_remove$study)

  imputed_studies <- vroom::vroom(glue::glue("{ld_block_data_dir}/{block}/imputed_studies.tsv"), show_col_types = F) |>
    dplyr::filter(study %in% imputed_snps_to_remove$study)

  print(glue::glue("{block}: Updating {nrow(imputed_studies)} imputed studies"))

  altered_studies <- lapply(seq_len(nrow(imputed_studies)), function(i) {
    study <- imputed_studies[i, ]
    study_name <- study$study
    specific_to_remove <- dplyr::filter(imputed_snps_to_remove, study == study_name & !is.na(bps_to_remove))
    if (nrow(specific_to_remove) == 0) {
      return(NULL)
    }

    print(paste(block, study$file))
    gwas <- vroom::vroom(study$file, show_col_types = F)
    updated_gwas <- dplyr::filter(gwas, !BP %in% specific_to_remove$bps_to_remove)
    rows_to_remove <- nrow(gwas) - nrow(updated_gwas)
    if (rows_to_remove == 0) {
      return(NULL)
    }
    # print(glue::glue('{block}: Removed {rows_to_remove} SNPs in {study$study}'))

    vroom::vroom_write(updated_gwas, study$file)
    return(study_name)
  })
  altered_studies <- unlist(altered_studies)

  print(glue::glue("{block}: Altered {length(altered_studies)} studies out of {length(unique(imputed_snps_to_remove$study))}")) # nolint: line_length_linter.
  if (length(altered_studies) == 0) {
    return()
  }

  finemapped_studies <- vroom::vroom(
    glue::glue("{ld_block_data_dir}/{block}/finemapped_studies.tsv"),
    show_col_types = F
  )

  finemapped_studies_to_alter <- finemapped_studies |>
    dplyr::filter(study %in% imputed_snps_to_remove$study)

  print(glue::glue("{block}: Updating {nrow(finemapped_studies_to_alter)} finemapped studies"))

  unchanged_finemapped_studies <- finemapped_studies |>
    dplyr::filter(!study %in% imputed_snps_to_remove$study)

  updated_finemapped_studies <- lapply(seq_len(nrow(finemapped_studies_to_alter)), function(i) {
    study <- finemapped_studies_to_alter[i, ]
    study_name <- study$study
    gwas <- vroom::vroom(study$file, show_col_types = F)
    specific_to_remove <- dplyr::filter(imputed_snps_to_remove, study == study_name & !is.na(bps_to_remove))

    if (nrow(specific_to_remove) == 0) {
      return(study)
    }

    if (nrow(gwas) == 0) {
      print(glue::glue("No rows in file: {study$file}, remove from finemapped studies"))
      return(NULL)
    }

    updated_gwas <- dplyr::filter(gwas, !BP %in% specific_to_remove$bps_to_remove)
    rows_to_remove <- nrow(gwas) - nrow(updated_gwas)

    if (rows_to_remove != 0) {
      # print(glue::glue('{block}: Removed {rows_to_remove} SNPs in {study$unique_study_id}'))
      vroom::vroom_write(updated_gwas, study$file)
    }
    if (nrow(updated_gwas) == 0) {
      print(glue::glue("No rows in file: {study$file}, remove from finemapped studies"))
      return(NULL)
    }

    # if the snp is not in the updated gwas, find the new snp most significant SNP
    if (!study$snp %in% updated_gwas$SNP) {
      updated_gwas$NEW_Z <- convert_lbf_to_abs_z(updated_gwas$LBF, updated_gwas$SE)
      interesting_snp <- updated_gwas[which.max(updated_gwas$NEW_Z), ]
      study$bp <- interesting_snp$BP
      study$snp <- interesting_snp$SNP
      study$min_p <- 2 * pnorm(-abs(interesting_snp$NEW_Z))
      # print(glue::glue('{block}: Found new SNP {study$snp} in updated gwas for {study$unique_study_id}'))
    }

    return(study)
  }) |> dplyr::bind_rows()

  updated_finemapped_studies <- dplyr::bind_rows(updated_finemapped_studies, unchanged_finemapped_studies)
  print(glue::glue("{block}: Updated finemapped studies: {nrow(updated_finemapped_studies)}, original: {nrow(finemapped_studies)}")) # nolint: line_length_linter.
  if (nrow(updated_finemapped_studies) != nrow(finemapped_studies)) {
    stop(glue::glue("ERROR: Updated finemapped studies: {nrow(updated_finemapped_studies)}, original: {nrow(finemapped_studies)}")) # nolint: line_length_linter.
  }
  vroom::vroom_write(updated_finemapped_studies, glue::glue("{ld_block_data_dir}/{block}/finemapped_studies.tsv"))

  non_significant_finemapped_studies <- updated_finemapped_studies |>
    dplyr::filter(min_p > lowest_p_value_threshold)
  print(glue::glue("{block}: Too weak finemapped studies: {nrow(non_significant_finemapped_studies)}"))

  coloc_pairwise_results <- vroom::vroom(
    glue::glue("{ld_block_data_dir}/{block}/coloc_pairwise_results.tsv.gz"),
    show_col_types = F
  )
  new_coloc_pairwise_results <- coloc_pairwise_results |>
    dplyr::filter(
      !(
        (PP.H4.abf > 0.5 | PP.H3.abf > 0.5) &
          (
            study_a %in% altered_studies |
              study_b %in% altered_studies |
              unique_study_a %in% non_significant_finemapped_studies$unique_study_id |
              unique_study_b %in% non_significant_finemapped_studies$unique_study_id
          )
      )
    )
  print(glue::glue("{block}: Removing {nrow(coloc_pairwise_results) - nrow(new_coloc_pairwise_results)} coloc pairwise results out of {nrow(coloc_pairwise_results)}")) # nolint: line_length_linter.
  vroom::vroom_write(
    new_coloc_pairwise_results,
    glue::glue("{ld_block_data_dir}/{block}/coloc_pairwise_results.tsv.gz")
  )
  return()
}

cleanup_all_problematic_snps <- function(blocks) {
  source("../pipeline_steps/gwas_calculations.R")
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  blocks <- ld_info$block

  blocks_to_skip <- vroom::vroom("finished_blocks.csv", show_col_types = F, delim = ",")$block
  blocks <- setdiff(blocks, blocks_to_skip)
  print(length(blocks))
  print(blocks)

  dont_print <- parallel::mclapply(blocks, mc.cores = 30, function(block) {
    # dont_print <- lapply(blocks, function(block) {
    print(block)
    tryCatch(
      {
        cleanup_bad_snps(block)
      },
      error = function(e) {
        print(glue::glue("Error in {block}: {e}"))
        stop(glue::glue("Error in {block}: {e}"))
      }
    )
    return()
  })
  return()
}

find_problematic_finemapped_results_for_ld_block <- function(ld_block) {
  finemapped_studies <- vroom::vroom(
    glue::glue("{ld_block_data_dir}/{ld_block}/finemapped_studies.tsv"),
    show_col_types = F
  )
  imputed_studies <- vroom::vroom(glue::glue("{ld_block_data_dir}/{ld_block}/imputed_studies.tsv"), show_col_types = F)

  all_problematic_finemapped_snps <- lapply(seq_len(nrow(finemapped_studies)), function(i) {
    finemapped_study <- finemapped_studies[i, ]
    imputed_study <- dplyr::filter(imputed_studies, study == finemapped_study$study)
    finemapped_gwas <- vroom::vroom(finemapped_study$file, show_col_types = F)

    if (nrow(finemapped_gwas) == 0) {
      print(glue::glue("ERROR: No rows in file: {finemapped_study$file}"))
      return(data.frame(unique_study_id = finemapped_study$unique_study_id, error = "No rows in file"))
    }

    finemapped_gwas <- dplyr::mutate(finemapped_gwas, P = 2 * pnorm(-abs(convert_lbf_to_abs_z(LBF, SE))))
    significant_finemapped_rows <- dplyr::filter(finemapped_gwas, P < lowest_p_value_threshold)
    if (nrow(significant_finemapped_rows) == 0) {
      return()
    }

    imputed_gwas <- vroom::vroom(imputed_study$file, show_col_types = F)

    if (nrow(imputed_gwas) == 0 || is.null(imputed_gwas$SNP) || is.na(imputed_gwas$SNP)) {
      print(glue::glue("{imputed_study$study} {finemapped_study$unique_study_id} has no SNPs?!?"))
      return()
    }

    problematic_finemapped_snps <- imputed_gwas |>
      dplyr::filter(SNP %in% significant_finemapped_rows$SNP & P > 1e-3) |>
      dplyr::select(SNP, BETA, SE, P) |>
      dplyr::mutate(unique_study_id = finemapped_study$unique_study_id) |>
      dplyr::left_join(dplyr::select(significant_finemapped_rows, SNP, LBF), by = "SNP")
    if (nrow(problematic_finemapped_snps) == 0) {
      return()
    }

    return(problematic_finemapped_snps)
  }) |>
    dplyr::bind_rows()

  if (nrow(all_problematic_finemapped_snps) == 0) {
    return()
  }
  print(glue::glue("{nrow(all_problematic_finemapped_snps)} SNPs over {length(unique(all_problematic_finemapped_snps$unique_study_id))} studies for {ld_block}")) # nolint: line_length_linter.
  vroom::vroom_write(
    all_problematic_finemapped_snps,
    glue::glue("{ld_block_data_dir}/{ld_block}/problematic_finemapped_snps.tsv")
  )
  return()
}

find_bad_imputations <- function() {
  source("../pipeline_steps/imputation_method.R")
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  blocks <- ld_info$block
  # blocks <- blocks[60:length(blocks)]
  parallel::mclapply(blocks, mc.cores = 35, function(block) {
    print(block)
    investigate_bad_imputation(block, glue::glue("{ld_block_data_dir}/{block}/imputed_studies.tsv"))
    return()
  })
  return()
}

investigate_bad_imputation <- function(ld_block, imputed_file) {
  imputed_studies <- vroom::vroom(imputed_file, show_col_types = F)
  ld_matrix <- vroom::vroom(
    glue::glue("{ld_reference_panel_dir}/{ld_block}.unphased.vcor1.gz"),
    col_names = F,
    show_col_types = F
  )
  to_remove_file <- glue::glue("{ld_block_data_dir}/{ld_block}/imputation_snps_to_remove.tsv")

  if (!file.exists(to_remove_file)) {
    to_remove <- data.frame(study = character(), bps_to_remove = numeric())
  } else {
    to_remove <- vroom::vroom(to_remove_file, show_col_types = F)
  }

  updated_to_remove <- lapply(seq_len(nrow(imputed_studies)), function(i) {
    study <- imputed_studies[i, ]
    gwas <- vroom::vroom(study$file, show_col_types = F)

    result <- filter_imputation_results(gwas, ld_matrix, min(gwas$BP), max(gwas$BP))

    if (!is.null(result$bps_to_remove) && length(result$bps_to_remove) > 0) {
      candidate_rows <- data.frame(study = study$study, bps_to_remove = result$bps_to_remove, stringsAsFactors = FALSE)
      if (nrow(to_remove) > 0) {
        return(dplyr::anti_join(candidate_rows, to_remove, by = c("study", "bps_to_remove")))
      } else {
        return(candidate_rows)
      }
    }
  })

  updated_to_remove_file <- glue::glue("{ld_block_data_dir}/{ld_block}/imputation_snps_to_remove_updated.tsv")
  print(glue::glue("{ld_block}: {length(updated_to_remove)} SNPs to remove"))
  vroom::vroom_write(dplyr::bind_rows(updated_to_remove), updated_to_remove_file)
  return()
}

repopulate_missing_finemapped_results <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  ld_info <- ld_info[15:nrow(ld_info), , drop = F]
  return()
}

update_trait_names <- function() {
  traits_processed <- vroom::vroom("/local-scratch/projects/genotype-phenotype-map/results/latest/traits_processed.tsv.gz") # nolint: line_length_linter.
  studies_processed <- vroom::vroom("/local-scratch/projects/genotype-phenotype-map/results/latest/studies_processed.tsv.gz") # nolint: line_length_linter.
  traits_processed <- dplyr::left_join(
    traits_processed,
    studies_processed[, c("study_name", "gene")],
    by = "study_name"
  )

  new_methqtl_trait_names <- paste(
    traits_processed$gene[grepl("methQTL", traits_processed$trait) & !is.na(traits_processed$gene)],
    traits_processed$trait[grepl("methQTL", traits_processed$trait) & !is.na(traits_processed$gene)]
  )
  traits_processed$trait[grepl(
    "methQTL",
    traits_processed$trait
  ) & !is.na(traits_processed$gene)] <- new_methqtl_trait_names

  sqtl_study_names <- traits_processed[grepl("sQTL", traits_processed$trait), ]$study_name
  sqtl_study_names <- sub("^.*[- ](chr.*):clu.*$", "\\1", sqtl_study_names)
  new_names <- paste(traits_processed$trait[grepl("sQTL", traits_processed$trait)], sqtl_study_names)
  traits_processed$trait[grepl("sQTL", traits_processed$trait)] <- new_names

  vroom::vroom_write(
    traits_processed,
    "/local-scratch/projects/genotype-phenotype-map/results/latest/traits_processed_new.tsv.gz"
  )
  return()
}

populate_godmc_gene_info <- function() {
  besd_epi <- vroom::vroom("/local-scratch/data/hg38/godmc/methylation.epi", col_names = F)
  sp <- vroom::vroom(glue::glue("{latest_results_dir}/studies_processed.tsv.gz"))
  epic <- vroom::vroom(glue::glue("{variant_annotation_dir}/EPICv2.hg38.manifest.gencode.v41.tsv.gz"))
  msa <- vroom::vroom(glue::glue("{variant_annotation_dir}/MSA.hg38.manifest.gencode.v41.tsv.gz")) |>
    dplyr::filter(!probeID %in% epic$probeID)
  gene_info <- vroom::vroom(glue::glue("{variant_annotation_dir}/gene_info.tsv"), show_col_types = F)

  all_methylation <- dplyr::bind_rows(epic, msa) |>
    dplyr::filter(!is.na(genesUniq))

  all_methylation$probe <- sub("_.*", "", all_methylation$probeID)
  all_methylation$gene <- sub(";.*", "", all_methylation$genesUniq)

  all_methylation$ensg <- ifelse(
    !grepl("ENSG", all_methylation$gene),
    gene_info$ensembl_id[match(all_methylation$gene, gene_info$gene)],
    all_methylation$gene
  )

  all_methylation$ensg <- ifelse(
    !grepl("ENSG", all_methylation$ensg),
    NA,
    all_methylation$ensg
  )

  all_methylation <- all_methylation |> dplyr::filter(!is.na(ensg))


  epic_for_epi <- all_methylation[, c("probe", "ensg")] |>
    dplyr::rename(X2 = probe, X5 = ensg) |>
    dplyr::distinct(X2, .keep_all = TRUE)

  epic_for_sp <- all_methylation[, c("probe", "gene", "ensg")] |>
    dplyr::distinct(probe, .keep_all = TRUE)

  sp <- sp |>
    dplyr::rows_update(epic_for_sp, by = "probe", unmatched = "ignore")

  besd_epi <- besd_epi |>
    dplyr::rows_update(epic_for_epi, by = "X2", unmatched = "ignore")
  besd_epi$X5[!grepl("ENSG", besd_epi$X5)] <- NA

  vroom::vroom_write(sp, glue::glue("{latest_results_dir}/studies_processed.tsv.gz"))
  vroom::vroom_write(besd_epi, "/local-scratch/data/hg38/godmc/methylation.epi", col_names = F)
  return()
}

fix_all_svg_extractions <- function() {
  source("../pipeline_steps/svg_helpers.R")
  studies <- vroom::vroom(glue::glue("{latest_results_dir}/studies_processed.tsv.gz"))
  study_extractions <- vroom::vroom(glue::glue("{latest_results_dir}/study_extractions.tsv.gz")) |>
    dplyr::left_join(studies, by = c("study" = "study_name"))

  study_extractions <- study_extractions[630000:nrow(study_extractions), ]
  # lapply(seq_len(nrow(study_extractions)), function(i) {
  parallel::mclapply(seq_len(nrow(study_extractions)), mc.cores = 50, function(i) {
    study <- study_extractions[i, ]
    print(i)
    gwas <- vroom::vroom(study$file, show_col_types = F)
    is_sparse <- study$data_type == data_types$methylation
    create_svg_for_ld_block(gwas, study$study, study$svg_file, study$ld_block, is_sparse = is_sparse)
    return()
  })
  return()
}

fix_bad_full_svgs <- function() {
  source("../pipeline_steps/svg_helpers.R")
  bad_svg_studies <- vroom::vroom(glue::glue("{latest_results_dir}/studies_processed.tsv.gz")) |>
    dplyr::filter(data_type == "phenotype" & variant_type == "common")

  # Get all bad_svg_studies rows after the row where study == 'ebi-a-GCST90025995'
  idx <- which(bad_svg_studies$study == "ebi-a-GCST90025995")
  if (length(idx) > 0 && idx < nrow(bad_svg_studies)) {
    bad_svg_studies <- bad_svg_studies[(idx + 1):nrow(bad_svg_studies), ]
  } else if (length(idx) > 0 && idx == nrow(bad_svg_studies)) {
    bad_svg_studies <- bad_svg_studies[0, ]
  }

  lapply(seq_len(nrow(bad_svg_studies)), function(i) {
    study <- bad_svg_studies[i, ]
    vcf_file <- glue::glue("{study$extracted_location}/vcf/hg38.vcf.gz")
    bcf_query <- glue::glue(
      "/home/bcftools/bcftools query ",
      '--format "[%ID]\t[%CHROM]\t[%POS]\t[%LP]" ',
      "{vcf_file}"
    )
    gwas <- system(bcf_query, wait = T, intern = T)
    gwas <- data.table::fread(text = gwas)

    colnames(gwas) <- c("RSID", "CHR", "BP", "LP")
    gwas <- gwas |> dplyr::mutate(LP = as.numeric(LP))
    max_lp <- max(gwas$LP, na.rm = TRUE)
    if (!is.na(max_lp) && (is.infinite(max_lp) || max_lp >= 300)) {
      print(study$study_name)
      print(max_lp)
      create_svgs_from_gwas(study, gwas)
    }
    return()
  })
  return()
}

fix_missing_snps_in_rare_results <- function() {
  source("../pipeline_steps/common_extraction_functions.R")
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]

  missing_snps <- vroom::vroom(glue::glue("{current_results_dir}/missing_snps_in_study_extractions.tsv")) |>
    dplyr::filter(grepl("-wes-", unique_study_id) & grepl("TRUE", snp))

  message(glue::glue("Fixing {nrow(missing_snps)} missing SNPs in study extractions"))
  dont_print <- lapply(seq_len(nrow(missing_snps)), function(i) {
    missing_snp <- missing_snps[i, ]
    message(glue::glue("Fixing {missing_snp$unique_study_id} {missing_snp$snp} {missing_snp$ld_block}"))
    gwas <- vroom::vroom(missing_snp$file, show_col_types = F) |>
      dplyr::mutate(
        EA = dplyr::case_when(
          grepl("TRUE", EA) ~ "T",
          T ~ "A"
        ),
        OA = dplyr::case_when(
          grepl("TRUE", OA) ~ "T",
          T ~ "A"
        ),
        SNP = dplyr::case_when(
          grepl("TRUE", SNP) ~ glue::glue("{CHR}:{BP}_{EA}_{OA}"),
          T ~ SNP
        )
      )

    # vroom::vroom_write(gwas, missing_snp$file)

    new_snp <- sub("TRUE", "T", missing_snp$snp)

    message(glue::glue("Updated {missing_snp$unique_study_id} to {new_snp}"))

    rare_results_file <- glue::glue("{ld_block_data_dir}/{missing_snp$ld_block}/compare_rare_results.tsv")
    rare_results <- vroom::vroom(rare_results_file, show_col_types = F)
    rare_results$candidate_snp[rare_results$candidate_snp == missing_snp$snp] <- new_snp
    message(glue::glue("Rows updated: {sum(rare_results$candidate_snp == missing_snp$snp)}"))

    vroom::vroom_write(rare_results, rare_results_file)
    return()
  })
  return()
}

fix_missing_snps_in_study_extractions <- function() {
  source("../pipeline_steps/common_extraction_functions.R")
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]

  missing_snps <- vroom::vroom(glue::glue("{current_results_dir}/missing_snps_in_study_extractions.tsv")) |>
    dplyr::filter(!grepl("-wes-", unique_study_id))

  message(glue::glue("Fixing {nrow(missing_snps)} missing SNPs in study extractions"))
  lapply(seq_len(nrow(missing_snps)), function(i) {
    missing_snp <- missing_snps[i, ]
    message(glue::glue("Fixing {missing_snp$unique_study_id} {missing_snp$snp}"))
    message(missing_snp$file_with_lbfs)
    gwas <- vroom::vroom(file.path(data_dir, missing_snp$file_with_lbfs), show_col_types = F) |>
      dplyr::filter(!is.na(CHR) & !is.na(BP) & !is.na(EA) & !is.na(OA) & !is.na(EAF)) |>
      dplyr::mutate(COMPRESSED_SNP = format_compressed_allele_snp_string(CHR, BP, EA, OA))

    new_snp <- gwas |>
      dplyr::filter(COMPRESSED_SNP == missing_snp$snp) |>
      dplyr::pull(SNP)

    if (length(new_snp) == 0) {
      message(glue::glue("No SNP found for {missing_snp$unique_study_id} {missing_snp$snp}, using max abs_beta_over_se")) # nolint: line_length_linter.
      new_snp <- gwas |>
        dplyr::filter(Z == max(Z)) |>
        dplyr::pull(SNP)
    }

    message(glue::glue("Updated {missing_snp$unique_study_id} to {new_snp}"))

    finemapped_studies_file <- glue::glue("{ld_block_data_dir}/{missing_snp$ld_block}/finemapped_studies.tsv")
    finemapped_studies <- vroom::vroom(finemapped_studies_file, show_col_types = F)
    finemapped_studies$snp[finemapped_studies$unique_study_id == missing_snp$unique_study_id] <- new_snp
    message(glue::glue("Rows updated: {sum(finemapped_studies$unique_study_id == missing_snp$unique_study_id)}"))

    vroom::vroom_write(finemapped_studies, finemapped_studies_file)
    return()
  })
  return()
}

delete_some_coloc_complete <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]

  target_date_str <- "2025-07-19" # The cutoff date (YYYY-MM-DD)
  file_to_delete <- "coloc_complete" # The specific file name to look for
  file_to_check <- "coloc_clustered_results.tsv.gz" # The specific file name to look for
  target_date <- as.Date(target_date_str)
  all_dirs <- ld_info$ld_block_data

  # Loop through each directory
  for (dir_path in all_dirs) {
    # print(dir_path)
    file_path <- file.path(dir_path, file_to_delete)
    file_path_check <- file.path(dir_path, file_to_check)

    # Check if the file exists in the current directory
    if (file.exists(file_path_check)) {
      # Get file information, specifically the modification time
      file_info <- file.info(file_path_check)
      file_mtime <- as.Date(file_info$mtime) # Convert modification time to Date
      message(file_mtime, " ", target_date)

      if (file_mtime < target_date) {
        cat(paste0("  -> '", file_to_check, "' is OLDER than ", target_date_str, ". Deleting...\n", file_path))
        file.remove(file_path)
      }
    } else {
      cat(paste0("  -> '", file_to_check, "' is missing, delete."))
      file.remove(file_path)
    }
  }
  return()
}

remove_duplicate_unique_study_ids <- function() {
  # duplicates <- vroom::vroom(glue::glue('{current_results_dir}/study_extractions.tsv.gz'))
  # duplicates <- duplicates[duplicated(duplicates$unique_study_id), ]

  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  # ld_info <- ld_info[ld_info$block == 'EUR/1/24201011-28100360', ]

  dont_print <- lapply(ld_info$ld_block_data, function(ld_block) {
    finemapped_studies_file <- glue::glue("{ld_block}/finemapped_studies.tsv")
    finemapped_studies <- vroom::vroom(finemapped_studies_file, show_col_types = F)
    dedup_finemapped_studies <- finemapped_studies[!duplicated(finemapped_studies$unique_study_id), ]
    print(paste("deduped finemapped studies:", nrow(finemapped_studies), "to", nrow(dedup_finemapped_studies)))
    vroom::vroom_write(dedup_finemapped_studies, finemapped_studies_file)
    return()
  })
  return()
}

fix_rare_unique_study_ids <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]

  dont_print <- lapply(ld_info$ld_block_data, function(ld_block) {
    print(ld_block)
    rare_results_file <- glue::glue("{ld_block}/compare_rare_results.tsv")
    if (!file.exists(rare_results_file)) {
      print(paste("file missing:", rare_results_file))
      return()
    }
    rare_results <- vroom::vroom(rare_results_file, show_col_types = F)

    rare_results <- rare_results |>
      tidyr::separate_rows(traits, min_ps, genes, files, sep = ", ") |>
      dplyr::mutate(traits = mapply(function(trait, snp) {
        new_bp <- strsplit(snp, ":")[[1]][2]
        new_bp <- gsub("_", "-", new_bp)
        return(sub("(.*)_[0-9A-Za-z-]+", paste0("\\1_", new_bp), trait))
      }, traits, candidate_snp)) |>
      dplyr::group_by(candidate_snp, ld_block) |>
      dplyr::summarise(
        traits = paste(traits, collapse = ", "),
        min_ps = paste(min_ps, collapse = ", "),
        genes = paste(genes, collapse = ", "),
        files = paste(files, collapse = ", "),
        .groups = "drop"
      )
    vroom::vroom_write(
      rare_results |> dplyr::select(traits, candidate_snp, min_ps, genes, ld_block, files),
      rare_results_file
    )
    return()
  })
  return()
}

remove_na_coloc_results <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  lapply(ld_info$ld_block_data, function(ld_block) {
    coloc_results_file <- glue::glue("{ld_block}/coloc_pairwise_results.tsv.gz")
    if (!file.exists(coloc_results_file)) {
      return()
    }
    coloc_results <- vroom::vroom(coloc_results_file, show_col_types = F)
    orig_size <- nrow(coloc_results)
    coloc_results <- dplyr::filter(coloc_results, !is.na(h4))
    new_size <- nrow(coloc_results)
    message(glue::glue("{ld_block}: removing {orig_size - new_size} rows: {(orig_size - new_size)/orig_size*100}%"))

    if (orig_size != new_size) {
      vroom::vroom_write(coloc_results, coloc_results_file)
    }
    return()
  })
  return()
}

fix_existing_min_p_values <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  ld_info <- ld_info[15:nrow(ld_info), , drop = F]

  silent <- lapply(seq_len(nrow(ld_info)), function(i) {
    gc()
    block <- ld_info[i, , drop = F]
    print(block$block)
    finemapped <- vroom::vroom(paste0(block$ld_block_data, "/finemapped_studies.tsv"), show_col_types = F)
    imputed <- vroom::vroom(paste0(block$ld_block_data, "/imputed_studies.tsv"), show_col_types = F)

    updated_p_vals <- lapply(seq_len(nrow(finemapped)), function(i) {
      finemap_study <- finemapped[i, , drop = F]
      finemap_p <- as.numeric(finemap_study[["min_p"]])

      more_than_one_finemap_file <- nrow(dplyr::filter(finemapped, study == finemap_study[["study"]])) > 1
      if (!more_than_one_finemap_file) {
        # message(paste('skipping', finemap_study[["unique_study_id"]]))
        return(finemap_study)
      }

      imputed_file <- dplyr::filter(imputed, study == finemap_study[["study"]])$file
      # message("Checking ", finemap_study[["unique_study_id"]], " ", imputed_file)
      if (length(imputed_file) == 0 || is.null(imputed_file) || is.na(imputed_file)) {
        return(finemap_study)
      }

      imputed_gwas <- vroom::vroom(imputed_file, show_col_types = F) |> dplyr::slice(which.min(P))
      imputed_p <- as.numeric(imputed_gwas$P)
      if (finemap_p < imputed_p) {
        message(paste(
          "updating study:",
          finemap_study[["unique_study_id"]],
          "from finemap:",
          finemap_p,
          "to imputed:",
          imputed_p
        ))
        finemap_study$min_p <- imputed_p
      }

      return(finemap_study)
    })

    finemapped <- do.call(rbind, updated_p_vals)
    message(nrow(finemapped), " finemapped studies after update")
    vroom::vroom_write(finemapped, paste0(block$ld_block_data, "/finemapped_studies.tsv"))
    return()
  })
  return()
}

add_missing_svgs_to_finemapped_studies <- function() {
  source("../pipeline_steps/svg_helpers.R")

  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]
  ld_info <- dplyr::filter(ld_info, block == "EUR/22/35695831-37164130")

  results <- lapply(seq_len(nrow(ld_info)), function(i) {
    block <- ld_info[i, ]
    print(block$block)
    finemapped_studies_file <- paste0(block$ld_block_data, "/finemapped_studies.tsv")
    finemapped_studies <- vroom::vroom(finemapped_studies_file, show_col_types = F)

    updated_studies <- lapply(seq_len(nrow(finemapped_studies)), function(j) {
      study <- finemapped_studies[j, ]
      if (!is.na(study$svg_file)) {
        return(study)
      }
      message("creating svg for", study$study)

      svg_file <- sub("finemapped", "svgs/extractions", study$file)
      svg_file <- sub("tsv.gz", "svg", svg_file)
      study$svg_file <- svg_file
      gwas <- vroom::vroom(study$file, show_col_types = F)
      create_svg_for_ld_block(gwas, study$study, svg_file)
      return(study)
    })

    updated_studies <- do.call(rbind, updated_studies)
    if (nrow(updated_studies) == nrow(finemapped_studies)) {
      vroom::vroom_write(updated_studies, finemapped_studies_file)
    } else {
      print(paste("ERROR: number of studies changed for", block$block))
    }
    return()
  })
  return()
}

big_update_to_finemapped_results <- function() {
  # Control data.table threading to prevent spawning new processes
  data.table::setDTthreads(1)

  # Control ggplot2 to prevent excessive process spawning
  options(ggplot2.parallel = FALSE)
  Sys.setenv(OMP_THREAD_LIMIT = 1)

  source("../pipeline_steps/svg_helpers.R")

  ld_blocks <- data.table::fread("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]

  ld_info <- ld_info[4:nrow(ld_info), ]
  ld_info <- dplyr::filter(ld_info, block == "EUR/22/35695831-37164130")
  print(ld_info)

  # STEP 1: Update unique_study_id to use ld block, as opposed to chr_bp
  # For debugging, use mc.cores = 1 to see errors more clearly
  # results <- parallel::mclapply(seq_len(nrow(ld_info)), mc.cores = 1, function(i) {
  results <- parallel::mclapply(seq_len(nrow(ld_info)), mc.cores = 30, function(i) {
    gc()
    return(tryCatch(
      {
        options(error = function() {
          message("Error in worker process:")
          traceback(20)
          quit(status = 1)
        })
        block_name <- ld_info[i, ]$block
        block_data <- ld_info[i, ]$ld_block_data

        message(paste("Processing", block_name))
        finemapped_studies_file <- paste0(block_data, "/finemapped_studies.tsv")
        finemapped_studies <- data.table::fread(finemapped_studies_file)

        if ("svg_file" %in% names(finemapped_studies)) {
          message(paste(block_name, "has already been updated"))
          return()
        }

        finemap_id <- as.numeric(sub(".*_", "", finemapped_studies$unique_study_id))
        finemapped_studies[, unique_study_id := paste0(study, "_", ld_block, "_", finemap_id)]

        imputed_studies_file <- paste0(block_data, "/imputed_studies.tsv")
        imputed_studies <- data.table::fread(imputed_studies_file)

        old_files <- finemapped_studies$file
        flattened_block_name <- gsub("[/-]", "_", block_name)
        new_files <- paste0(sub("(.*/).*", "\\1", old_files), flattened_block_name, "_", finemap_id, ".tsv.gz")

        svg_files <- c()
        new_lbf_data <- c()
        finemap_full_gwas_with_lbf_files <- paste0(
          extracted_study_dir,
          "/",
          finemapped_studies$study,
          "/finemapped/",
          flattened_block_name,
          "_with_lbf.tsv.gz"
        )
        imputed_full_gwas_with_lbf_files <- paste0(
          extracted_study_dir,
          "/",
          imputed_studies$study,
          "/finemapped/",
          flattened_block_name,
          "_with_lbf.tsv.gz"
        )

        for (i in seq_along(imputed_studies$study)) {
          study <- imputed_studies[i, ]
          imputed_gwas <- data.table::fread(study$file,
            select = c("SNP", "CHR", "BP", "EA", "OA", "EAF", "Z", "BETA", "SE", "IMPUTED")
          )
          new_lbf_data[[study$study]] <- imputed_gwas
        }

        message(paste(
          block_name,
          "processing",
          length(old_files),
          "finemapped studies, creating lbf, svgs, and updating coloc and finemapped results"
        ))
        for (file_index in seq_along(old_files)) {
          specific_study <- finemapped_studies[file_index, ]
          finemapped_gwas <- data.table::fread(old_files[file_index],
            select = c("SNP", "CHR", "BP", "Z", "SE", "EAF", "IMPUTED")
          )
          if (!"Z" %in% names(finemapped_gwas)) {
            message(paste("Z missing for", old_files[file_index]))
          }
          finemapped_gwas[, LBF := convert_z_to_lbf(Z, SE, EAF, specific_study$sample_size, specific_study$category)]

          finemap_id <- as.numeric(sub(".*_", "", specific_study$unique_study_id))
          lbf_id <- paste0("LBF_", finemap_id)
          lbf_data <- finemapped_gwas[, .(SNP, LBF)]
          data.table::setnames(lbf_data, "LBF", lbf_id)
          new_lbf_data[[specific_study$study]] <- new_lbf_data[[specific_study$study]][lbf_data, on = "SNP"]

          data.table::fwrite(finemapped_gwas, new_files[file_index], sep = "\t")

          finemapped_studies[file_index, file := new_files[file_index]]
          # svg_files[[file_index]] <- create_svg_for_ld_block(finemapped_studies[file_index, ])
        }

        message(paste(block_name, "updating finemapped and coloc studies files"))
        finemapped_studies[, svg_file := as.character(svg_files)]
        finemapped_studies[, file_with_lbfs := as.character(finemap_full_gwas_with_lbf_files)]

        # coloc_pairwise_results_file <- paste0(block_data, '/coloc_pairwise_results.tsv.gz')
        # coloc_pairwise_results <- data.table::fread(coloc_pairwise_results_file)
        # finemap_id_a <- as.numeric(sub(".*_", "", coloc_pairwise_results$unique_study_a))
        # finemap_id_b <- as.numeric(sub(".*_", "", coloc_pairwise_results$unique_study_b))
        # coloc_pairwise_results[, unique_study_a := paste0(study_a, '_', block_name, '_', finemap_id_a)]
        # coloc_pairwise_results[, unique_study_b := paste0(study_b, '_', block_name, '_', finemap_id_b)]

        message(paste(block_name, "updating", nrow(imputed_studies), "imputed studies with LBF data and saving"))
        results <- lapply(seq_along(imputed_studies$study), function(i) {
          study <- imputed_studies[i, ]
          data.table::fwrite(new_lbf_data[[study$study]], imputed_full_gwas_with_lbf_files[i], sep = "\t")
          return()
        })

        data.table::fwrite(finemapped_studies, paste0(finemapped_studies_file), sep = "\t")
        # data.table::fwrite(coloc_pairwise_results, paste0(coloc_pairwise_results_file), sep = '\t')
        return(paste("Success:", block_name))
      },
      error = function(e) {
        message(paste("Error in worker process for block", i, ":", e$message))
        message("Full error:")
        print(e)
        return(paste("Error:", e$message))
      }
    ))
  })

  # Check results for errors
  error_results <- results[sapply(results, function(x) grepl("^Error:", x))]
  if (length(error_results) > 0) {
    message("Errors found in worker processes:")
    print(error_results)
  }
  return()
  # Rprof(NULL)
  # prof_result <- summaryRprof()
  # saveRDS(prof_result, 'prof_result.rds')
}


create_svgs_for_all_phenotypes <- function() {
  source("../pipeline_steps/svg_helpers.R")

  studies <- vroom::vroom(glue::glue(results_dir, "latest/studies_processed.tsv.gz"), show_col_types = F) |>
    dplyr::filter(data_type == "phenotype" & variant_type == "common")

  # One fork per study (mc.preschedule = FALSE) so memory is released after each study and uneven study sizes
  # balance out. Each worker holds a full GWAS + ggplot in memory, so keep this well below the core count.
  parallel::mclapply(seq_len(nrow(studies)), mc.cores = 30, mc.preschedule = FALSE, function(i) {
    data.table::setDTthreads(1)
    study <- studies[i, ]
    # Skip studies already re-rendered with the compressed y axis (full.json gained compression_start_lp)
    json_file <- glue::glue("{study$extracted_location}/svgs/full.json")
    already_fixed <- file.exists(json_file) &&
      any(grepl("compression_start_lp", readLines(json_file, warn = FALSE), fixed = TRUE))
    if (already_fixed) {
      message(glue::glue("Skipping {study$study_name} as it has already been fixed"))
      return(invisible(NULL))
    }

    print(study$study_name)
    dir.create(glue::glue("{study$extracted_location}/svgs"), showWarnings = F, recursive = T)

    vcf_file <- glue::glue("{study$extracted_location}/vcf/hg38.vcf.gz")
    bcf_query <- glue::glue(
      "/home/bcftools/bcftools query ",
      '--format "[%ID]\t[%CHROM]\t[%POS]\t[%LP]" ',
      "{vcf_file}"
    )
    gwas <- system(bcf_query, wait = T, intern = T)
    gwas <- data.table::fread(text = gwas)

    colnames(gwas) <- c("RSID", "CHR", "BP", "LP")
    gwas <- gwas |> dplyr::mutate(LP = as.numeric(LP))

    create_svgs_from_gwas(study, gwas)
    return(invisible(NULL))
  })
  return(invisible(NULL))
}

rejoin_imputed_studies <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- dplyr::filter(ld_info, dir.exists(ld_block_data))

  blocks <- ld_info$block
  for (block in blocks) {
    backup_ld_block <- glue::glue("/local-scratch/projects/genotype-phenotype-map/backup/data/ld_blocks/{block}")
    ld_block <- glue::glue("/local-scratch/projects/genotype-phenotype-map/data/ld_blocks/{block}")

    imputed_studies_file <- glue::glue("{ld_block}/imputed_studies.tsv")
    file.copy(imputed_studies_file, glue::glue("{imputed_studies_file}.backup"))
    backup_imputed_studies_file <- glue::glue("{backup_ld_block}/imputed_studies.tsv")

    print(file.info(imputed_studies_file)$mtime)
    update_me <- file.info(imputed_studies_file)$mtime > "2025-06-20"
    print(update_me)
    if (!update_me) {
      print(paste("NO UPDATE NEEDED:", block))
      next
    }

    backup_imputed_studies <- vroom::vroom(backup_imputed_studies_file, show_col_types = F) |>
      dplyr::mutate(time_taken = as.character(time_taken))
    imputed_studies <- vroom::vroom(imputed_studies_file, show_col_types = F) |>
      dplyr::mutate(time_taken = as.character(time_taken))

    imputed_studies <- dplyr::bind_rows(imputed_studies, backup_imputed_studies) |>
      dplyr::distinct(study, .keep_all = T)

    message(glue::glue("Updated imputed {block}: {nrow(imputed_studies)}"))

    vroom::vroom_write(imputed_studies, imputed_studies_file)
  }
  return(invisible(NULL))
}

delete_still_bad_finemapped_studies <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- dplyr::filter(ld_info, dir.exists(ld_block_data))

  blocks <- ld_info$ld_block_data
  for (ld_block in blocks) {
    print(ld_block)
    studies_to_remove <- vroom::vroom(glue::glue("{ld_block}/imputed_studies.tsv.backup"), show_col_types = F)
    finemapped_studies_file <- glue::glue("{ld_block}/finemapped_studies.tsv")
    finemapped_studies <- vroom::vroom(finemapped_studies_file, show_col_types = F)

    good_finemapped_studies <- dplyr::filter(finemapped_studies, !study %in% studies_to_remove$study)
    bad_finemapped_studies <- dplyr::filter(finemapped_studies, study %in% studies_to_remove$study)
    message(paste("removing", nrow(bad_finemapped_studies), "finemapped studies from", ld_block))
    vroom::vroom_write(good_finemapped_studies, finemapped_studies_file)

    pairwise_coloc_file <- glue::glue("{ld_block}/coloc_pairwise_results.tsv.gz")
    pairwise_coloc <- vroom::vroom(pairwise_coloc_file, show_col_types = F)
    good_pairwise_coloc <- dplyr::filter(
      pairwise_coloc, !study_a %in% studies_to_remove$study & !study_b %in% studies_to_remove$study
    )
    bad_pairwise_coloc <- dplyr::filter(
      pairwise_coloc, study_a %in% studies_to_remove$study | study_b %in% studies_to_remove$study
    )
    message(paste("removing", nrow(bad_pairwise_coloc), "pairwise coloc studies from", ld_block))
    vroom::vroom_write(good_pairwise_coloc, pairwise_coloc_file)
  }
  return(invisible(NULL))
}

delete_bad_imputations <- function() {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv")
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- dplyr::filter(ld_info, dir.exists(ld_block_data))

  block_data <- c("/local-scratch/projects/genotype-phenotype-map/data/ld_blocks/EUR/1/101384499-103762931/")

  parallel::mclapply(block_data, mc.cores = 10, function(ld_block) {
    print(ld_block)
    imputed_studies_file <- glue::glue("{ld_block}/imputed_studies.tsv")
    imputed_studies <- vroom::vroom(imputed_studies_file, show_col_types = F)

    bad_studies <- apply(imputed_studies, 1, function(imputed_study) {
      file <- imputed_study[["file"]]
      if (!file.exists(file)) {
        return(data.frame(ld_block = ld_block, study = imputed_study[["study"]], file = file))
      }
      imputed_gwas <- vroom::vroom(file, show_col_types = F)
      if (sum(is.na(imputed_gwas$SE)) > 0 || any(imputed_gwas$SE <= 0)) {
        return(data.frame(ld_block = ld_block, study = imputed_study[["study"]], file = file))
      }
    }) |> dplyr::bind_rows()

    message(paste("removing", nrow(bad_studies), "imputed studies from", ld_block))
    good_imputed_studies <- dplyr::filter(imputed_studies, !file %in% bad_studies$file)
    vroom::vroom_write(good_imputed_studies, imputed_studies_file)

    finemapped_studies_file <- glue::glue("{ld_block}/finemapped_studies.tsv")
    finemapped_studies <- vroom::vroom(finemapped_studies_file, show_col_types = F)

    good_finemapped_studies <- dplyr::filter(finemapped_studies, !study %in% bad_studies$study)
    bad_finemapped_studies <- dplyr::filter(finemapped_studies, study %in% bad_studies$study)
    message(paste("removing", nrow(bad_finemapped_studies), "finemapped studies from", ld_block))
    vroom::vroom_write(good_finemapped_studies, finemapped_studies_file)

    pairwise_coloc_file <- glue::glue("{ld_block}/coloc_pairwise_results.tsv.gz")
    pairwise_coloc <- vroom::vroom(pairwise_coloc_file, show_col_types = F)
    good_pairwise_coloc <- dplyr::filter(
      pairwise_coloc,
      !study_a %in% bad_studies$study & !study_b %in% bad_studies$study
    )
    bad_pairwise_coloc <- dplyr::filter(pairwise_coloc, study_a %in% bad_studies$study | study_b %in% bad_studies$study)
    message(paste("removing", nrow(bad_pairwise_coloc), "pairwise coloc studies from", ld_block))
    vroom::vroom_write(good_pairwise_coloc, pairwise_coloc_file)
    return()
  })
  return()
}

update_existing_eafs <- function() {
  ld_block_matrices <- list()
  study_to_remove <- "/local-scratch/projects/genotype-phenotype-map/data/study/ebi-a-GCST000758/"

  all_studies <- Sys.glob(paste0(extracted_study_dir, "[a-zC-Z]*/"))
  print(length(all_studies))
  remove_to <- match(study_to_remove, all_studies)
  all_studies <- all_studies[-seq(remove_to)]
  print(length(all_studies))

  for (study in all_studies) {
    extracted_snps_file <- paste0(study, "/extracted_snps.tsv")
    if (!file.exists(extracted_snps_file)) {
      print(paste("EXTRACTION MISSING: ", extracted_snps_file))
      next
    }

    extracted_snps <- vroom::vroom(extracted_snps_file, show_col_types = F)
    if (nrow(extracted_snps) == 0) next

    apply(extracted_snps, 1, function(extraction) {
      ld_region <- extraction[["ld_region"]]
      if (ld_region == "//_") {
        return()
      }

      if (is.null(ld_block_matrices[[ld_region]])) {
        ld_block_matrices[[ld_region]] <- vroom::vroom(
          paste0(ld_reference_panel_dir, ld_region, ".tsv"),
          show_col_types = F
        )
      }

      ld_block_matrix <- ld_block_matrices[[ld_region]]

      original_gwas <- vroom::vroom(extraction[["file"]], show_col_types = F)

      if (!all(is.na(as.numeric(original_gwas$EAF)))) {
        print(paste("EAF already included: ", extraction[["file"]]))
        return()
      }

      imputed_study <- sub("original", "imputed", extraction[["file"]])
      if (!file.exists(imputed_study)) {
        print(paste("IMPUTATION MISSING: ", imputed_study))
        return()
      }
      imputed_gwas <- vroom::vroom(imputed_study, show_col_types = F)
      print(imputed_study)
      updated_imputed_gwas <- flippy_flippy(ld_block_matrix, imputed_gwas)
      vroom::vroom_write(updated_imputed_gwas, imputed_study)

      finemapped_studies <- sub("original", "finemapped", extraction[["file"]])
      finemap_file_prefix <- sub("\\..*", "", finemapped_studies)
      all_finemaps <- Sys.glob(paste0(finemap_file_prefix, "*"))

      if (length(all_finemaps) == 0) {
        print(paste("FINEMAPPING MISSING: ", finemap_file_prefix))
        return()
      }

      for (finemap_study in all_finemaps) {
        finemap_gwas <- vroom::vroom(finemap_study, show_col_types = F)
        print(finemap_study)
        updated_finemap_gwas <- flippy_flippy(ld_block_matrix, finemap_gwas)
        vroom::vroom_write(updated_finemap_gwas, finemap_study)
      }
      return()
    })
  }
  return()
}


standardise_z_scores <- function() {
  library(parallel)
  all_studies <- Sys.glob(paste0(extracted_study_dir, "*/"))
  study_to_remove <- "/local-scratch/projects/genotype-phenotype-map/data/study/GTEx-sqtl-cis-Cells-Cultured-fibroblasts-chr1-chr1:100921841:100961828:clu-44102:ENSG00000162695-11/" # nolint: line_length_linter.
  remove_to <- match(study_to_remove, all_studies)
  all_studies <- all_studies[-seq(remove_to)]
  print(length(all_studies))

  results <- mclapply(X = all_studies, mc.cores = 100, FUN = function(study) {
    print(paste("standardising", study))
    extracted_snps_file <- paste0(study, "/extracted_snps.tsv")
    if (!file.exists(extracted_snps_file)) {
      print(paste("EXTRACTION MISSING: ", extracted_snps_file))
      return()
    }
    extracted_snps <- vroom::vroom(extracted_snps_file, show_col_types = F)
    if (nrow(extracted_snps) == 0) {
      return()
    }

    apply(extracted_snps, 1, function(extraction) {
      standardised_imputed_study <- sub("original", "imputed", extraction[["file"]])
      old_imputed_study <- sub("study/", "study_fix/study/", standardised_imputed_study)
      if (!file.exists(standardised_imputed_study)) {
        print(paste("IMPUTATION MISSING: ", standardised_imputed_study))
        return()
      }
      standardised_imputed_gwas <- vroom::vroom(standardised_imputed_study, show_col_types = F)
      old_imputed_gwas <- vroom::vroom(old_imputed_study, show_col_types = F)
      updated_imputed_gwas <- fix_z_score_direction(old_imputed_gwas, standardised_imputed_gwas)

      if (any((updated_imputed_gwas$Z * updated_imputed_gwas$BETA) < 0, na.rm = T)) {
        quit(paste("ERROR: ", standardised_imputed_study, "BETA and Z still dont match"))
      }

      vroom::vroom_write(updated_imputed_gwas, standardised_imputed_study)

      finemapped_studies <- sub("original", "finemapped", extraction[["file"]])
      finemap_file_prefix <- sub("\\..*", "", finemapped_studies)
      all_finemaps <- Sys.glob(paste0(finemap_file_prefix, "*"))

      if (length(all_finemaps) == 0) {
        print(paste("FINEMAPPING MISSING: ", finemap_file_prefix))
        return()
      }

      for (standardised_finemap_study in all_finemaps) {
        old_finemapped_study <- sub("study/", "study_fix/study/", standardised_finemap_study)

        standardised_finemap_gwas <- vroom::vroom(standardised_finemap_study, show_col_types = F)
        old_finemap_gwas <- vroom::vroom(old_finemapped_study, show_col_types = F)

        updated_finemap_gwas <- fix_z_score_direction(old_finemap_gwas, standardised_finemap_gwas)
        if (any((updated_finemap_gwas$Z * updated_finemap_gwas$BETA) < 0, na.rm = T)) {
          quit(paste("ERROR: ", standardised_finemap_gwas, "BETA and Z still dont match"))
        }
        vroom::vroom_write(updated_finemap_gwas, standardised_finemap_study)
      }
      return()
    })
    return()
  })
  return()
}

fix_z_score_direction <- function(old_gwas, standardised_gwas) {
  to_flip <- (old_gwas$EA > old_gwas$OA) & (!old_gwas$EA %in% c("D", "I"))
  print(paste("flipping", sum(to_flip), "z scores"))
  if (any(to_flip)) {
    standardised_gwas$Z[to_flip] <- -1 * standardised_gwas$Z[to_flip]
  }

  return(standardised_gwas)
}


update_studies_processed <- function() {
  studies_processed_file <- paste0(paste0(results_dir, "studies_processed.tsv"))
  studies_processed <- vroom::vroom(studies_processed_file, delim = "\t", show_col_types = F)
  studies_processed$study_name <- sub("\\.", "-", studies_processed$study_name)

  studies_processed$study_name <- sub(
    "BrainMeta-cis-eqtl-BrainMeta-cis-eQTL",
    "BrainMeta-cis-eQTL",
    studies_processed$study_name
  )
  studies_processed$study_name <- sub("Brain-eMeta-Brain-eMeta", "Brain-eMeta-full", studies_processed$study_name)

  vroom::vroom_write(studies_processed, studies_processed_file)
  return()
}

update_extracted_snps <- function() {
  brain_studies <- Sys.glob(paste0(extracted_study_dir, "BrainMeta*/"))

  dont_print <- lapply(brain_studies, function(study) {
    extracted_snps_file <- paste0(study, "/extracted_snps.tsv")
    extracted_snps <- vroom::vroom(extracted_snps_file, show_col_types = F)
    if (nrow(extracted_snps) > 0) print(extracted_snps_file)

    extracted_snps$file <- sub("BrainMeta-cis-eqtl-BrainMeta-cis-eQTL", "BrainMeta-cis-eQTL", extracted_snps$file)
    extracted_snps$file <- sub("Brain-eMeta-Brain-eMeta", "Brain-eMeta-full", extracted_snps$file)
    extracted_snps$file[grepl(
      "BrainMeta-cis-eQTL",
      extracted_snps$file
    )] <- sub("\\.", "-", extracted_snps$file[grepl("BrainMeta-cis-eQTL", extracted_snps$file)])

    vroom::vroom_write(extracted_snps, extracted_snps_file)
    return()
  })
  return()
}


brain_meta_updates <- function() {
  ld_regions <- vroom::vroom("../pipeline_steps/data/ld_regions.tsv")
  ld_info <- construct_ld_block(ld_regions$ancestry, ld_regions$chr, ld_regions$start, ld_regions$stop)

  lapply(ld_info$ld_block_data, function(ld_block) {
    print(ld_block)
    extracted_studies_file <- paste0(ld_block, "/extracted_studies.tsv")
    if (!file.exists(extracted_studies_file)) {
      return()
    }

    extracted_studies <- vroom::vroom(extracted_studies_file, show_col_types = F)

    extracted_studies$ancestry <- "EUR"
    extracted_studies$study <- sub(
      "BrainMeta-cis-eqtl-BrainMeta-cis-eQTL",
      "BrainMeta-cis-eQTL",
      extracted_studies$study
    )
    extracted_studies$study <- sub("Brain-eMeta-Brain-eMeta", "Brain-eMeta-full", extracted_studies$study)
    extracted_studies$study <- sub("\\.", "-", extracted_studies$study)
    extracted_studies$file <- sub("BrainMeta-cis-eqtl-BrainMeta-cis-eQTL", "BrainMeta-cis-eQTL", extracted_studies$file)
    extracted_studies$file <- sub("Brain-eMeta-Brain-eMeta", "Brain-eMeta-full", extracted_studies$file)
    extracted_studies$file[grepl(
      "BrainMeta-cis-eQTL",
      extracted_studies$file
    )] <- sub("\\.", "-", extracted_studies$file[grepl("BrainMeta-cis-eQTL", extracted_studies$file)])

    vroom::vroom_write(extracted_studies, extracted_studies_file)


    imputed_studies_file <- paste0(ld_block, "/imputed_studies.tsv")
    if (!file.exists(imputed_studies_file)) {
      return()
    }

    imputed_studies <- vroom::vroom(imputed_studies_file, show_col_types = F)

    imputed_studies$ancestry <- "EUR"
    imputed_studies$study <- sub("BrainMeta-cis-eqtl-BrainMeta-cis-eQTL", "BrainMeta-cis-eQTL", imputed_studies$study)
    imputed_studies$study <- sub("Brain-eMeta-Brain-eMeta", "Brain-eMeta-full", imputed_studies$study)
    imputed_studies$study <- sub("\\.", "-", imputed_studies$study)
    imputed_studies$file <- sub("BrainMeta-cis-eqtl-BrainMeta-cis-eQTL", "BrainMeta-cis-eQTL", imputed_studies$file)
    imputed_studies$file <- sub("Brain-eMeta-Brain-eMeta", "Brain-eMeta-full", imputed_studies$file)
    imputed_studies$file[grepl(
      "BrainMeta-cis-eQTL",
      imputed_studies$file
    )] <- sub("\\.", "-", imputed_studies$file[grepl("BrainMeta-cis-eQTL", imputed_studies$file)])

    vroom::vroom_write(imputed_studies, imputed_studies_file)

    finemapped_studies_file <- paste0(ld_block, "/finemapped_studies.tsv")
    if (!file.exists(finemapped_studies_file)) {
      return()
    }

    finemapped_studies <- vroom::vroom(finemapped_studies_file, show_col_types = F)

    finemapped_studies$ancestry <- "EUR"
    finemapped_studies$study <- sub(
      "BrainMeta-cis-eqtl-BrainMeta-cis-eQTL",
      "BrainMeta-cis-eQTL",
      finemapped_studies$study
    )
    finemapped_studies$study <- sub("Brain-eMeta-Brain-eMeta", "Brain-eMeta-full", finemapped_studies$study)
    finemapped_studies$study <- sub("\\.", "-", finemapped_studies$study)
    finemapped_studies$unique_study_id <- sub(
      "BrainMeta-cis-eqtl-BrainMeta-cis-eQTL",
      "BrainMeta-cis-eQTL",
      finemapped_studies$unique_study_id
    )
    finemapped_studies$unique_study_id <- sub(
      "Brain-eMeta-Brain-eMeta",
      "Brain-eMeta-full",
      finemapped_studies$unique_study_id
    )
    finemapped_studies$unique_study_id <- sub("\\.", "-", finemapped_studies$unique_study_id)
    finemapped_studies$unique_study_id <- gsub(" ", "", finemapped_studies$unique_study_id)
    fill_study_name <- grepl("^EUR", finemapped_studies$unique_study_id)
    finemapped_studies$unique_study_id[fill_study_name] <- paste0(
      finemapped_studies$study[fill_study_name],
      "_",
      finemapped_studies$unique_study_id[fill_study_name]
    )

    finemapped_studies$file <- sub(
      "BrainMeta-cis-eqtl-BrainMeta-cis-eQTL",
      "BrainMeta-cis-eQTL",
      finemapped_studies$file
    )
    finemapped_studies$file <- sub("Brain-eMeta-Brain-eMeta", "Brain-eMeta-full", finemapped_studies$file)

    chr_bp_version <- sub(
      "^[^_]*_",
      "",
      finemapped_studies$unique_study_id[grepl("BrainMeta-cis-eQTL", finemapped_studies$unique_study_id)]
    )
    move_to <- paste0(
      extracted_study_dir,
      finemapped_studies$study[grepl("BrainMeta-cis-eQTL", finemapped_studies$unique_study_id)],
      "/finemapped/EUR_",
      chr_bp_version,
      ".tsv.gz"
    )
    file.copy(finemapped_studies$file[grepl("BrainMeta-cis-eQTL", finemapped_studies$file)], move_to)

    finemapped_studies$file[grepl("BrainMeta-cis-eQTL", finemapped_studies$file)] <- move_to

    fill_eur <- !grepl("EUR", finemapped_studies$unique_study_id)
    finemapped_studies$unique_study_id[fill_eur] <- sub("_", "_EUR_", finemapped_studies$unique_study_id[fill_eur])

    no_min_p_finemapped <- finemapped_studies[is.na(finemapped_studies$min_p), ]
    actual_min_ps <- lapply(no_min_p_finemapped$file, function(file) {
      return(min(vroom::vroom(file, show_col_types = F)$P))
    })
    finemapped_studies$min_p[is.na(finemapped_studies$min_p)] <- unlist(actual_min_ps)

    vroom::vroom_write(finemapped_studies, finemapped_studies_file)
    return()
  })
  return()
}

update_imputed_studies <- function() {
  ld_regions <- vroom::vroom("../pipeline_steps/data/ld_regions.tsv")
  ld_info <- construct_ld_block(ld_regions$ancestry, ld_regions$chr, ld_regions$start, ld_regions$stop)

  lapply(ld_info$ld_block_data, function(ld_block) {
    extracted_studies_file <- paste0(ld_block, "/extracted_studies.tsv")
    imputed_studies_file <- paste0(ld_block, "/imputed_studies.tsv")
    if (!file.exists(extracted_studies_file)) {
      return()
    }

    extracted_studies <- vroom::vroom(extracted_studies_file, show_col_types = F)
    imputed_studies <- vroom::vroom(imputed_studies_file, col_types = vroom::cols(
      chr = vroom::col_character(),
      bp = vroom::col_number(),
      p_value_threshold = vroom::col_number(),
      eaf_from_reference_panel = vroom::col_logical(),
      sample_size = vroom::col_number()
    ), show_col_types = F)
    if (nrow(extracted_studies) == nrow(imputed_studies)) {
      return()
    }
    print(paste(ld_block, "sizes are different...", nrow(extracted_studies) - nrow(imputed_studies)))

    add_to_imputed <- apply(extracted_studies, 1, function(extracted_study) {
      already_in_imputed <- dplyr::filter(imputed_studies, study == extracted_study["study"])
      if (nrow(already_in_imputed) > 0) {
        return()
      }

      imputed_study <- sub("original", "imputed", extracted_study[["file"]])
      if (!file.exists(imputed_study)) {
        return()
      }

      eaf_from_reference_panel <- ifelse(grepl("GTEx", extracted_study["study"]), TRUE, NA)

      return(data.frame(
        study = extracted_study["study"],
        file = extracted_study["file"],
        chr = extracted_study["chr"],
        bp = as.numeric(extracted_study["bp"]),
        p_value_threshold = as.numeric(extracted_study["p_value_threshold"]),
        sample_size = as.numeric(extracted_study["sample_size"]),
        cis_trans = extracted_study["cis_trans"],
        rows_imputed = NA, eaf_from_reference_panel = eaf_from_reference_panel
      ))
    }) |> dplyr::bind_rows()

    imputed_studies <- dplyr::bind_rows(imputed_studies, add_to_imputed) |> dplyr::distinct()
    vroom::vroom_write(imputed_studies, imputed_studies_file)
    return()
  })
  return()
}

update_finemapped_studies <- function() {
  ld_regions <- vroom::vroom("../pipeline_steps/data/ld_regions.tsv")
  ld_regions <- ld_regions[ld_regions$chr >= 12, ]
  ld_info <- construct_ld_block(ld_regions$ancestry, ld_regions$chr, ld_regions$start, ld_regions$stop)

  lapply(ld_info$ld_block_data, function(ld_block) {
    finemapped_studies_file <- paste0(ld_block, "/finemapped_studies.tsv")
    imputed_studies_file <- paste0(ld_block, "/imputed_studies.tsv")
    if (!file.exists(finemapped_studies_file)) {
      return()
    }
    print(ld_block)

    imputed_studies <- vroom::vroom(imputed_studies_file, show_col_types = F)
    finemapped_studies <- vroom::vroom(finemapped_studies_file, col_types = vroom::cols(
      chr = vroom::col_character(),
      bp = vroom::col_number(),
      min_p = vroom::col_number(),
      p_value_threshold = vroom::col_number(),
      sample_size = vroom::col_number()
    ), show_col_types = F)

    if (nrow(imputed_studies) == 0) {
      return()
    }
    add_to_finemapped <- apply(imputed_studies, 1, function(imputed_study) {
      finemap_file_prefix <- sub("imputed", "finemapped", imputed_study[["file"]])
      finemap_file_prefix <- sub("\\..*", "", finemap_file_prefix)
      finemap_files <- Sys.glob(paste0(finemap_file_prefix, "*"))

      if (length(finemap_files) == 0) {
        return()
      }
      if (nrow(dplyr::filter(finemapped_studies, grepl(finemap_file_prefix, file))) > 0) {
        return()
      }

      unique_study_ids <- file_prefix(finemap_files)
      message <- if (length(finemap_files) > 1) "success" else NA

      bps <- lapply(finemap_files, function(file) {
        finemap <- vroom::vroom(file, show_col_types = F)
        min <- finemap[which.min(finemap$P), ]
        return(data.frame(bp = min$BP, min_p = min$P))
      }) |> dplyr::bind_rows()

      print(unique_study_ids)
      print(finemap_files)
      print(bps$bp)
      print(bps$min_p)

      return(data.frame(
        study = imputed_study["study"],
        unique_study_id = unique_study_ids,
        file = finemap_files,
        chr = imputed_study["chr"],
        bp = as.numeric(bps$bp),
        p_value_threshold = as.numeric(imputed_study["p_value_threshold"]),
        sample_size = as.numeric(imputed_study["sample_size"]),
        cis_trans = imputed_study["cis_trans"],
        message = message, min_p = bps$min_p
      ))
    }) |>
      dplyr::bind_rows()

    if (nrow(add_to_finemapped) == 0) {
      return()
    }
    print(paste("missing imputed from finemapped", nrow(add_to_finemapped)))

    finemapped_studies <- dplyr::bind_rows(finemapped_studies, add_to_finemapped) |> dplyr::distinct()
    vroom::vroom_write(finemapped_studies, finemapped_studies_file)
    return()
  })
  return()
}

populate_json_for_besd <- function() {
  gtex <- vroom::vroom("/local-scratch/projects/genotype-phenotype-map/GTEx_portal.csv")

  gtex$Tissue <- gsub("[ -]", "_", gtex$Tissue)
  gtex$Tissue <- gsub("_+", "_", gtex$Tissue)
  gtex$Tissue <- gsub("[()]", "", gtex$Tissue)

  apply(gtex, 1, function(tissue) {
    metadata <- list(
      sample_size = as.numeric(tissue["# RNASeq and Genotyped samples"]),
      ancestry = "EUR",
      cis_trans = "cis",
      category = "continuous"
    )
    metadata_json <- jsonlite::toJSON(metadata, auto_unbox = T, pretty = T)
    file_name <- paste0("/local-scratch/data/GTEx-cis/", tissue["Tissue"], ".json")
    write(metadata_json, file_name)
    return()
  })
  return()
}

remove_imputed_and_finemapped_results_from_pipeline <- function(study_pattern) {
  NUM_PARALLEL_JOBS <- 100

  all_studies <- Sys.glob(paste0(extracted_study_dir, study_pattern, "*/"))
  # study_to_remove <- '/local-scratch/projects/genotype-phenotype-map/data/study/study-name'
  # remove_to <- match(study_to_remove, all_studies)
  # all_studies <- all_studies[-seq(remove_to)]

  results <- parallel::mclapply(X = all_studies, mc.cores = NUM_PARALLEL_JOBS, FUN = function(study_dir) {
    print(paste("changing:", study_dir))
    study_id <- basename(study_dir)
    extracted_snps_file <- paste0(study_dir, "/extracted_snps.tsv")
    if (!file.exists(extracted_snps_file)) {
      print(paste("EXTRACTION MISSING: ", extracted_snps_file))
      return()
    }
    extracted_snps <- vroom::vroom(extracted_snps_file, show_col_types = F)
    if (nrow(extracted_snps) == 0) {
      return()
    }

    apply(extracted_snps, 1, function(extraction) {
      ld_block <- paste0(ld_block_data_dir, extraction[["ld_region"]])

      imputed_studies_file <- paste0(ld_block, "/imputed_studies.tsv")
      if (!file.exists(imputed_studies_file)) {
        print(paste("IMPUTED STUDIES FILE MISSING:", imputed_studies_file))
        return()
      }

      imputed_studies <- vroom::vroom(imputed_studies_file, show_col_types = F)
      entries <- nrow(imputed_studies)
      imputed_studies <- dplyr::filter(imputed_studies, !study == study_id)
      print(paste("removed", entries - nrow(imputed_studies), "rows from imputed_studies"))
      vroom::vroom_write(imputed_studies, imputed_studies_file)
      imputed_files <- Sys.glob(paste0(study_dir, "/imputed/*"))
      file.remove(imputed_files)


      finemapped_studies_file <- paste0(ld_block, "/finemapped_studies.tsv")
      if (!file.exists(finemapped_studies_file)) {
        print(paste("FINEMAPPED STUDIES FILE MISSING:", finemapped_studies_file))
        return()
      }

      finemapped_studies <- vroom::vroom(finemapped_studies_file, show_col_types = F)
      entries <- nrow(finemapped_studies)
      finemapped_studies <- dplyr::filter(finemapped_studies, !study == study_id)
      print(paste("removed", entries - nrow(finemapped_studies), "rows from finemapped_studies"))
      vroom::vroom_write(finemapped_studies, finemapped_studies_file)
      return()
    })
    finemapped_files <- Sys.glob(paste0(study_dir, "/finemapped/*"))
    file.remove(finemapped_files)
    return()
  })
  return()
}

print_alleles_to_flip <- function() {
  flipped_dir <- paste0(thousand_genomes_dir, "/flipped/")
  bims <- Sys.glob(paste0(flipped_dir, "*.bim"))

  lapply(bims, function(bim_file) {
    bim <- vroom::vroom(bim_file, col_names = F)
    print(names(bim))
    bim <- bim[(bim$X5 > bim$X6), ]
    vroom::vroom_write(dplyr::select(bim, X2), paste0(bim_file, "_toflip"), col_names = F)
    return()
  })
  return()
}

# One-off: some imputed files (written around 2026-09-29) are missing the IMPUTED column, which breaks finemapping.
# Removes them from imputed_studies.tsv, along with their finemapped and pairwise coloc results,
# so the pipeline re-imputes, re-finemaps and re-colocs them on the next run.
remove_imputations_missing_imputed_column <- function() {
  ld_block_dirs <- dirname(Sys.glob(glue::glue("{ld_block_data_dir}*/*/*/imputed_studies.tsv")))
  message(glue::glue("Checking {length(ld_block_dirs)} LD blocks"))

  removed <- parallel::mclapply(ld_block_dirs, mc.cores = 20, mc.preschedule = FALSE, function(ld_block_dir) {
    imputed_studies_file <- file.path(ld_block_dir, "imputed_studies.tsv")
    imputed_studies <- vroom::vroom(imputed_studies_file, show_col_types = F, col_types = imputed_column_types)

    missing_imputed_column <- vapply(imputed_studies$file, function(file) {
      if (!file.exists(file)) {
        return(FALSE)
      }
      header <- readLines(file, n = 1)
      return(length(header) == 0 || !"IMPUTED" %in% strsplit(header, "\t")[[1]])
    }, logical(1))

    bad_studies <- imputed_studies[missing_imputed_column, , drop = FALSE]
    if (nrow(bad_studies) == 0) {
      return(NULL)
    }
    message(glue::glue("{ld_block_dir}: removing {nrow(bad_studies)} imputed studies"))
    vroom::vroom_write(dplyr::filter(imputed_studies, !file %in% bad_studies$file), imputed_studies_file)

    finemapped_studies_file <- file.path(ld_block_dir, "finemapped_studies.tsv")
    if (file.exists(finemapped_studies_file)) {
      finemapped_studies <- vroom::vroom(finemapped_studies_file, show_col_types = F)
      if (any(finemapped_studies$study %in% bad_studies$study)) {
        vroom::vroom_write(dplyr::filter(finemapped_studies, !study %in% bad_studies$study), finemapped_studies_file)
      }
    }

    flattened_block_name <- flattened_ld_block_name(sub(ld_block_data_dir, "", ld_block_dir, fixed = TRUE))
    study_dirs <- dirname(dirname(bad_studies$file))
    finemapped_files <- Sys.glob(glue::glue("{study_dirs}/finemapped/{flattened_block_name}_*"))
    file.remove(finemapped_files)

    pairwise_coloc_file <- file.path(ld_block_dir, "coloc_pairwise_results.tsv.gz")
    if (file.exists(pairwise_coloc_file)) {
      pairwise_coloc <- vroom::vroom(pairwise_coloc_file, show_col_types = F)
      bad_coloc_rows <- pairwise_coloc$study_a %in% bad_studies$study | pairwise_coloc$study_b %in% bad_studies$study
      if (any(bad_coloc_rows)) {
        vroom::vroom_write(pairwise_coloc[!bad_coloc_rows, ], pairwise_coloc_file)
      }
    }

    return(dplyr::select(bad_studies, study, file, ld_block))
  }) |> dplyr::bind_rows()

  message(glue::glue(
    "Removed {nrow(removed)} imputed files across {length(unique(removed$ld_block))} LD blocks ",
    "({length(unique(removed$study))} studies)"
  ))
  return(removed)
}

# One-off (Nov 2026): relabel cis/trans in every finemapped_studies.tsv by distance from each credible set's lead to
# its study's own gene body (cis_trans_by_gene_distance, the rule finemap now applies), so finemapping isn't rerun.
# Fixes cis blocks that the pre-4-Oct-2026 finemap bug set entirely to trans, neighbouring LD blocks inside the cis
# window, and UKB-PPP studies whose .epi probe positions are GRCh37. Only rows labelled cis or trans with a gene
# position change. Every changed row is written to log_file (with its old label) so the change can be reverted.
# Run with dry_run = TRUE first, and only while the pipeline is not finemapping; patch study_extractions.tsv.gz with
# relabel_study_extractions_from_log() (or rerun compile_results.R) and rerun create_db_from_results.R afterwards.
# Dec 2026: rerun after the rule started turning genome-wide BESD (deCODE, UKB-PPP) cis credible sets over 1Mb from
# their gene trans, which the whole-LD-block cis extraction had tagged cis up to 25Mb away.
relabel_finemapped_cis_trans_by_gene_distance <- function(
  dry_run = TRUE,
  mc.cores = 20,
  studies_processed_file = glue::glue("{current_results_dir}/studies_processed.tsv.gz"),
  log_file = glue::glue(
    "{pipeline_metadata_dir}/cis_trans_relabel_{ifelse(dry_run, 'dry_run', 'log')}_",
    "{format(Sys.time(), '%Y%m%d_%H%M')}.tsv"
  )
) {
  # [f] stops pgrep matching the sh -c that system() runs it in
  finemap_pids <- suppressWarnings(system("pgrep -f '[f]inemap_studies_in_ld_block.R'", intern = TRUE))
  if (!dry_run && length(finemap_pids) > 0) {
    stop("finemap_studies_in_ld_block.R is running, and would overwrite the relabelled finemapped_studies.tsv files")
  }
  gene_positions <- vroom::vroom(
    studies_processed_file,
    col_types = vroom::cols_only(
      study_name = "c", data_type = "c", data_format = "c", study_location = "c", gene = "c", ensg = "c"
    ),
    show_col_types = FALSE
  ) |>
    load_study_gene_positions()
  message(glue::glue("{sum(!is.na(gene_positions$gene_chr))} / {nrow(gene_positions)} studies have a gene position"))
  message(glue::glue("{sum(gene_positions$genome_wide_besd)} genome-wide BESD studies"))

  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv", show_col_types = FALSE)
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]

  changes <- parallel::mclapply(ld_info$block, mc.cores = mc.cores, function(block) {
    finemapped_studies_file <- glue::glue("{ld_block_data_dir}/{block}/finemapped_studies.tsv")
    if (!file.exists(finemapped_studies_file)) {
      return(NULL)
    }
    # altrep = FALSE, so the log rows aren't read lazily from the file after it is rewritten below
    finemapped_studies <- vroom::vroom(
      finemapped_studies_file,
      show_col_types = FALSE,
      col_types = finemapped_column_types,
      altrep = FALSE
    )
    relabelled <- finemapped_studies |>
      dplyr::left_join(gene_positions, by = c("study" = "study_name")) |>
      dplyr::mutate(new_cis_trans = cis_trans_by_gene_distance(
        cis_trans, chr, bp, gene_chr, gene_start, gene_stop, genome_wide_besd
      ))
    if (nrow(relabelled) != nrow(finemapped_studies)) {
      stop(glue::glue("{block}: row count changed after joining gene positions"))
    }

    changed <- relabelled |> dplyr::filter(dplyr::coalesce(cis_trans != new_cis_trans, FALSE))
    if (nrow(changed) == 0) {
      return(NULL)
    }

    if (!dry_run) {
      finemapped_studies$cis_trans <- relabelled$new_cis_trans
      vroom::vroom_write(finemapped_studies, finemapped_studies_file)
    }
    return(dplyr::select(changed, ld_block, unique_study_id, study, chr, bp, old_cis_trans = cis_trans, new_cis_trans))
  })

  failed <- vapply(changes, function(change) return(inherits(change, "try-error")), logical(1))
  if (any(failed)) {
    stop(glue::glue("{sum(failed)} LD blocks failed: {paste(ld_info$block[failed], collapse = ', ')}"))
  }
  changes <- dplyr::bind_rows(changes)

  vroom::vroom_write(changes, log_file)
  message(glue::glue(
    "{ifelse(dry_run, 'Dry run: would relabel', 'Relabelled')} {nrow(changes)} credible sets in ",
    "{length(unique(changes$ld_block))} LD blocks ({length(unique(changes$study))} studies). Log: {log_file}"
  ))
  print(changes |> dplyr::count(source = sub("-.*", "", study), old_cis_trans, new_cis_trans))
  return(invisible(changes))
}

# (study, ld_block) keys of extractions tagged cis by their QTL source, from every extracted_studies.tsv. A study with
# both cis and trans extractions in the same LD block is left out, as its credible sets can't be matched to one.
load_cis_tagged_extraction_keys <- function(mc.cores = 20) {
  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv", show_col_types = FALSE)
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]

  keys <- parallel::mclapply(ld_info$block, mc.cores = mc.cores, function(block) {
    extracted_studies_file <- glue::glue("{ld_block_data_dir}/{block}/extracted_studies.tsv")
    if (!file.exists(extracted_studies_file)) {
      return(NULL)
    }
    labels <- vroom::vroom(
      extracted_studies_file,
      col_types = vroom::cols_only(study = "c", cis_trans = "c"),
      show_col_types = FALSE
    ) |>
      dplyr::distinct(study, cis_trans)
    cis_studies <- labels$study[dplyr::coalesce(labels$cis_trans == cis_trans$cis_only, FALSE)]
    not_cis_studies <- labels$study[!dplyr::coalesce(labels$cis_trans == cis_trans$cis_only, FALSE)]
    return(paste(setdiff(cis_studies, not_cis_studies), block))
  })

  failed <- vapply(keys, function(key) return(inherits(key, "try-error")), logical(1))
  if (any(failed)) {
    stop(glue::glue("{sum(failed)} LD blocks failed: {paste(ld_info$block[failed], collapse = ', ')}"))
  }
  keys <- unlist(keys)
  message(glue::glue("{length(keys)} cis-tagged study extractions"))
  return(keys)
}

# One-off (Nov 2026): cis labels from the QTL source are kept, however far a credible set is from its gene (the rule
# finemap now applies). Earlier finemap code turned cis credible sets trans when they were 1Mb or more from the
# extraction's lead SNP, and relabel_finemapped_cis_trans_by_gene_distance() (applied 2026-11-24) turned them trans
# when they were over 1Mb from their gene. This sets every trans credible set whose extraction was tagged cis back to
# cis in each finemapped_studies.tsv. Every changed row is written to log_file (with its old label) so the change can
# be reverted. Run with dry_run = TRUE first, and only while the pipeline is not finemapping.
restore_source_cis_in_finemapped_studies <- function(
  dry_run = TRUE,
  mc.cores = 20,
  log_file = glue::glue(
    "{pipeline_metadata_dir}/cis_restore_finemapped_{ifelse(dry_run, 'dry_run', 'log')}_",
    "{format(Sys.time(), '%Y%m%d_%H%M')}.tsv"
  )
) {
  cis_tagged_keys <- load_cis_tagged_extraction_keys(mc.cores)

  ld_blocks <- vroom::vroom("../pipeline_steps/data/ld_blocks.tsv", show_col_types = FALSE)
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
  ld_info <- ld_info[dir.exists(ld_info$ld_block_data), ]

  changes <- parallel::mclapply(ld_info$block, mc.cores = mc.cores, function(block) {
    finemapped_studies_file <- glue::glue("{ld_block_data_dir}/{block}/finemapped_studies.tsv")
    if (!file.exists(finemapped_studies_file)) {
      return(NULL)
    }
    finemapped_studies <- vroom::vroom(
      finemapped_studies_file,
      show_col_types = FALSE,
      col_types = finemapped_column_types
    )
    to_restore <- dplyr::coalesce(finemapped_studies$cis_trans == cis_trans$trans_only, FALSE) &
      paste(finemapped_studies$study, finemapped_studies$ld_block) %in% cis_tagged_keys
    if (!any(to_restore)) {
      return(NULL)
    }
    changed <- finemapped_studies[to_restore, ] |>
      dplyr::select(ld_block, unique_study_id, study, chr, bp, old_cis_trans = cis_trans) |>
      dplyr::mutate(new_cis_trans = cis_trans$cis_only)

    if (!dry_run) {
      finemapped_studies$cis_trans[to_restore] <- cis_trans$cis_only
      vroom::vroom_write(finemapped_studies, finemapped_studies_file)
    }
    return(changed)
  })

  failed <- vapply(changes, function(change) return(inherits(change, "try-error")), logical(1))
  if (any(failed)) {
    stop(glue::glue("{sum(failed)} LD blocks failed: {paste(ld_info$block[failed], collapse = ', ')}"))
  }
  changes <- dplyr::bind_rows(changes)

  vroom::vroom_write(changes, log_file)
  message(glue::glue(
    "{ifelse(dry_run, 'Dry run: would restore', 'Restored')} cis for {nrow(changes)} credible sets in ",
    "{length(unique(changes$ld_block))} LD blocks ({length(unique(changes$study))} studies). Log: {log_file}"
  ))
  print(changes |> dplyr::count(source = sub("-.*", "", study)))
  return(invisible(changes))
}

# One-off (Nov 2026): the same cis restore for a results version's study_extractions.tsv.gz (e.g. current or 1.0.0),
# instead of recompiling it, as only the cis_trans column changes. Every column is read and written as text, so nothing
# else is reformatted, and the patched file is checked to differ from the original in exactly the restored cis_trans
# values. The original is kept as study_extractions_pre_cis_restore.tsv.gz. Rerun create_db_from_results.R
# --studies_db_only for the version afterwards.
restore_source_cis_in_study_extractions <- function(
  version_results_dir,
  dry_run = TRUE,
  mc.cores = 20,
  log_file = glue::glue(
    "{pipeline_metadata_dir}/cis_restore_study_extractions_{basename(version_results_dir)}_",
    "{ifelse(dry_run, 'dry_run', 'log')}_{format(Sys.time(), '%Y%m%d_%H%M')}.tsv"
  )
) {
  study_extractions_file <- file.path(version_results_dir, "study_extractions.tsv.gz")
  backup_file <- file.path(version_results_dir, "study_extractions_pre_cis_restore.tsv.gz")
  patched_file <- file.path(version_results_dir, "study_extractions_patched.tsv.gz")
  read_as_text <- function(file) {
    return(vroom::vroom(
      file,
      delim = "\t",
      col_types = vroom::cols(.default = "c"),
      na = character(),
      quote = "",
      trim_ws = FALSE,
      show_col_types = FALSE
    ))
  }

  cis_tagged_keys <- load_cis_tagged_extraction_keys(mc.cores)
  study_extractions <- read_as_text(study_extractions_file)
  to_restore <- study_extractions$cis_trans == cis_trans$trans_only &
    paste(study_extractions$study, study_extractions$ld_block) %in% cis_tagged_keys
  changes <- study_extractions[to_restore, ] |>
    dplyr::select(ld_block, unique_study_id, study, chr, bp, old_cis_trans = cis_trans) |>
    dplyr::mutate(new_cis_trans = cis_trans$cis_only)
  vroom::vroom_write(changes, log_file)
  message(glue::glue(
    "{ifelse(dry_run, 'Dry run: would restore', 'Restoring')} cis for {nrow(changes)} of {nrow(study_extractions)} ",
    "study_extractions rows ({length(unique(changes$study))} studies). Log: {log_file}"
  ))
  print(changes |> dplyr::count(source = sub("-.*", "", study)))
  if (dry_run || nrow(changes) == 0) {
    return(invisible(changes))
  }

  if (!file.exists(backup_file)) {
    file.copy(study_extractions_file, backup_file, copy.date = TRUE)
  }
  original <- study_extractions
  study_extractions$cis_trans[to_restore] <- cis_trans$cis_only
  vroom::vroom_write(study_extractions, patched_file, delim = "\t", quote = "none", escape = "none", na = "NA")

  patched <- read_as_text(patched_file)
  other_columns <- setdiff(colnames(original), "cis_trans")
  if (!identical(as.data.frame(original[other_columns]), as.data.frame(patched[other_columns]))) {
    stop(glue::glue("Columns other than cis_trans changed in {patched_file}; {study_extractions_file} is unchanged"))
  }
  n_changed <- sum(original$cis_trans != patched$cis_trans)
  if (n_changed != nrow(changes)) {
    stop(glue::glue("{n_changed} cis_trans values changed, not {nrow(changes)}; {study_extractions_file} is unchanged"))
  }

  file.rename(patched_file, study_extractions_file)
  message(glue::glue("Patched {study_extractions_file} (original kept as {backup_file})"))
  return(invisible(changes))
}


# One-off (Dec 2026): apply a relabel_finemapped_cis_trans_by_gene_distance() log to a results version's
# study_extractions.tsv.gz, instead of recompiling it, as only the cis_trans column changes. Rows are matched on
# unique_study_id and must still have the log's old label. Every column is read and written as text, so nothing else is
# reformatted, and the patched file is checked to differ from the original in exactly the relabelled cis_trans values.
# The original is kept as study_extractions_pre_cis_relabel.tsv.gz. Rerun create_db_from_results.R --studies_db_only
# for the version afterwards.
relabel_study_extractions_from_log <- function(version_results_dir, relabel_log_file, dry_run = TRUE) {
  study_extractions_file <- file.path(version_results_dir, "study_extractions.tsv.gz")
  backup_file <- file.path(version_results_dir, "study_extractions_pre_cis_relabel.tsv.gz")
  patched_file <- file.path(version_results_dir, "study_extractions_patched.tsv.gz")
  read_as_text <- function(file) {
    return(vroom::vroom(
      file,
      delim = "\t",
      col_types = vroom::cols(.default = "c"),
      na = character(),
      quote = "",
      trim_ws = FALSE,
      show_col_types = FALSE
    ))
  }

  relabel_log <- read_as_text(relabel_log_file)
  study_extractions <- read_as_text(study_extractions_file)
  log_row <- match(study_extractions$unique_study_id, relabel_log$unique_study_id)
  to_relabel <- !is.na(log_row)
  new_labels <- relabel_log$new_cis_trans[log_row[to_relabel]]
  if (any(study_extractions$cis_trans[to_relabel] != relabel_log$old_cis_trans[log_row[to_relabel]])) {
    stop(glue::glue("Some study_extractions cis_trans labels don't match the old labels in {relabel_log_file}"))
  }
  changes <- study_extractions[to_relabel, ] |>
    dplyr::select(ld_block, unique_study_id, study, chr, bp, old_cis_trans = cis_trans) |>
    dplyr::mutate(new_cis_trans = new_labels)
  message(glue::glue(
    "{ifelse(dry_run, 'Dry run: would relabel', 'Relabelling')} {nrow(changes)} of {nrow(study_extractions)} ",
    "study_extractions rows ({nrow(relabel_log)} credible sets in the log)"
  ))
  print(changes |> dplyr::count(source = sub("-.*", "", study), old_cis_trans, new_cis_trans))
  if (dry_run || nrow(changes) == 0) {
    return(invisible(changes))
  }

  if (!file.exists(backup_file)) {
    file.copy(study_extractions_file, backup_file, copy.date = TRUE)
  }
  original <- study_extractions
  study_extractions$cis_trans[to_relabel] <- new_labels
  vroom::vroom_write(study_extractions, patched_file, delim = "\t", quote = "none", escape = "none", na = "NA")

  patched <- read_as_text(patched_file)
  other_columns <- setdiff(colnames(original), "cis_trans")
  if (!identical(as.data.frame(original[other_columns]), as.data.frame(patched[other_columns]))) {
    stop(glue::glue("Columns other than cis_trans changed in {patched_file}; {study_extractions_file} is unchanged"))
  }
  n_changed <- sum(original$cis_trans != patched$cis_trans)
  if (n_changed != nrow(changes)) {
    stop(glue::glue("{n_changed} cis_trans values changed, not {nrow(changes)}; {study_extractions_file} is unchanged"))
  }

  file.rename(patched_file, study_extractions_file)
  message(glue::glue("Patched {study_extractions_file} (original kept as {backup_file})"))
  return(invisible(changes))
}


# One-off (Dec 2026): the rare half ({name}-rare) of a summary_stats or ogquery GWAS now keeps only rare variants at
# P <= its p_value_threshold (filter_rare_variants). Rare halves extracted before that change kept every rare variant
# in any LD block whose best rare variant passed, which for a big GWAS is nearly every block. This trims their
# extracted/ and standardised/ files to P <= threshold, in place (through a temp file that is checked first).
# Results do not change: compare_rare, rare_significant_variants and rare_results only use
# P <= lowest_p_value_threshold.
# associations_full.db will then hold these studies' rare variants only where P <= threshold, as for new rare halves.
# Every extracted block keeps at least its top hit, so no extraction disappears. The rare tsv sources (genebass,
# backman, az_exwas) and GWAS uploads are not touched. Don't run it while the pipeline is running.
# Studies come from latest/studies_processed.tsv.gz and, if it exists, pipeline_metadata/studies_to_process.tsv, so
# rare halves extracted by a run that was stopped before compile are trimmed too.
#   dry_run = TRUE: lists the studies and their file sizes, and estimates the saving from sample_files files
#   dry_run = FALSE: trims every file and writes a per-file report to pipeline_metadata/
trim_rare_half_files <- function(
  studies_files = c(
    glue::glue("{latest_results_dir}/studies_processed.tsv.gz"),
    pipeline_metadata_file_paths()$studies_to_process
  ),
  dry_run = TRUE,
  sample_files = 50,
  mc.cores = 20
) {
  needed_columns <- c("study_name", "data_format", "variant_type", "p_value_threshold", "extracted_location")
  studies_files <- studies_files[file.exists(studies_files)]
  studies <- dplyr::bind_rows(lapply(studies_files, function(file) {
    studies_in_file <- vroom::vroom(
      file,
      col_types = vroom::cols(.default = vroom::col_character()),
      show_col_types = FALSE
    ) |>
      dplyr::select(dplyr::all_of(needed_columns))
    return(studies_in_file)
  })) |>
    dplyr::filter(
      data_format %in% c("summary_stats", "ogquery"),
      !is.na(variant_type) & variant_type != variant_types$common
    ) |>
    dplyr::distinct(study_name, .keep_all = TRUE) |>
    dplyr::mutate(p_value_threshold = dplyr::coalesce(as.numeric(p_value_threshold), lowest_p_value_threshold))

  files <- dplyr::bind_rows(lapply(seq_len(nrow(studies)), function(i) {
    location <- studies$extracted_location[i]
    found <- c(
      Sys.glob(file.path(location, "extracted", "*.tsv.gz")),
      Sys.glob(file.path(location, "standardised", "*.tsv.gz"))
    )
    if (length(found) == 0) {
      return(NULL)
    }
    return(data.frame(
      study = studies$study_name[i],
      file = found,
      p_value_threshold = studies$p_value_threshold[i],
      bytes_before = file.size(found)
    ))
  }))
  message(glue::glue(
    "{nrow(studies)} rare halves of summary_stats / ogquery GWAS; {nrow(files)} files, ",
    "{round(sum(files$bytes_before) / 1e9, 1)} GB"
  ))
  if (nrow(files) == 0) {
    return(invisible(files))
  }

  read_as_text <- function(file) {
    return(vroom::vroom(
      file,
      delim = "\t",
      col_types = vroom::cols(.default = vroom::col_character()),
      show_col_types = FALSE,
      progress = FALSE
    ))
  }
  rows_to_keep <- function(gwas, p_value_threshold) {
    p <- suppressWarnings(as.numeric(gwas$P))
    keep <- !is.na(p) & p <= p_value_threshold
    return(keep)
  }

  trim_one <- function(i) {
    file <- files$file[i]
    gwas <- read_as_text(file)
    out <- data.frame(file = file, rows_before = nrow(gwas), rows_after = NA_integer_, bytes_after = NA_real_)
    if (!"P" %in% colnames(gwas)) {
      out$status <- "no P column, left as is"
      return(out)
    }
    keep <- rows_to_keep(gwas, files$p_value_threshold[i])
    out$rows_after <- sum(keep)
    if (all(keep)) {
      out$bytes_after <- files$bytes_before[i]
      out$status <- "already trimmed"
      return(out)
    }
    if (dry_run) {
      out$status <- "would trim"
      return(out)
    }
    temp_file <- sub("\\.tsv\\.gz$", ".trim_tmp.tsv.gz", file)
    vroom::vroom_write(gwas[keep, ], temp_file, delim = "\t", na = "NA")
    written <- read_as_text(temp_file)
    written_matches <- nrow(written) == sum(keep) && identical(colnames(written), colnames(gwas)) &&
      identical(as.data.frame(written), as.data.frame(gwas[keep, ]))
    if (!written_matches) {
      unlink(temp_file)
      out$status <- "check failed, left as is"
      return(out)
    }
    file.rename(temp_file, file)
    out$bytes_after <- file.size(file)
    out$status <- "trimmed"
    return(out)
  }

  if (dry_run) {
    set.seed(1)
    sampled <- sample(seq_len(nrow(files)), min(sample_files, nrow(files)))
    report <- dplyr::bind_rows(parallel::mclapply(sampled, trim_one, mc.cores = mc.cores))
    kept_fraction <- sum(report$rows_after, na.rm = TRUE) / sum(report$rows_before[!is.na(report$rows_after)])
    by_study <- files |>
      dplyr::group_by(study) |>
      dplyr::summarise(files = dplyr::n(), gb = round(sum(bytes_before) / 1e9, 2), .groups = "drop") |>
      dplyr::arrange(dplyr::desc(gb))
    print(head(by_study, 20))
    message(glue::glue(
      "Dry run: in {nrow(report)} sampled files, {round(100 * kept_fraction, 2)}% of rows have P <= threshold. ",
      "Run with dry_run = FALSE to trim."
    ))
    return(invisible(list(files = files, sample = report)))
  }

  report <- dplyr::bind_rows(parallel::mclapply(seq_len(nrow(files)), trim_one, mc.cores = mc.cores))
  report <- dplyr::left_join(files, report, by = "file")
  report_file <- glue::glue("{pipeline_metadata_dir}/trim_rare_half_files_{format(Sys.Date(), '%Y%m%d')}.tsv")
  vroom::vroom_write(report, report_file)
  message(glue::glue(
    "Trimmed {sum(report$status == 'trimmed')} of {nrow(report)} files: ",
    "{round(sum(report$bytes_before) / 1e9, 1)} GB -> ",
    "{round(sum(dplyr::coalesce(report$bytes_after, report$bytes_before)) / 1e9, 1)} GB. ",
    "Not trimmed: {sum(!report$status %in% c('trimmed', 'already trimmed'))} (see {report_file})"
  ))
  return(invisible(report))
}


# One-off (Dec 2026): 25 az_exwas proteins, whose names are not one Ensembl gene symbol (complexes such as FUT3_FUT5,
# and names such as NTproBNP), all had FAM172A as their gene in studies_processed.tsv.gz. They get the gene that UKB-PPP
# has for the same Olink assay, or its older symbol where the AZ results use that, as compile_results.R labels a rare
# result cis when the two are equal. Rerun compile_results.R and create_db_from_results.R for the version afterwards.
# The original is kept as studies_processed_pre_az_gene_fix.tsv.gz.
fix_az_exwas_protein_genes <- function(version_results_dir, dry_run = TRUE) {
  correct_genes <- c(
    "ukb-wes-az-00012120" = "FUT3", "ukb-wes-az-00012169" = "AMY1A", "ukb-wes-az-00012250" = "C10orf99",
    "ukb-wes-az-00012421" = "IL12A", "ukb-wes-az-00012651" = "C6orf58", "ukb-wes-az-00012662" = "LGALS7",
    "ukb-wes-az-00012803" = "C1orf56", "ukb-wes-az-00012824" = "MICA", "ukb-wes-az-00012906" = "MYLPF",
    "ukb-wes-az-00013036" = "NPPB", "ukb-wes-az-00013098" = "PALM2AKAP2", "ukb-wes-az-00013514" = "C1orf116",
    "ukb-wes-az-00013569" = "C17orf49", "ukb-wes-az-00013727" = "SPACA5", "ukb-wes-az-00013994" = "BOLA2",
    "ukb-wes-az-00014119" = "WARS", "ukb-wes-az-00014434" = "CERT1", "ukb-wes-az-00014451" = "CGB3",
    "ukb-wes-az-00014481" = "CKMT1A", "ukb-wes-az-00014636" = "CTAG1A", "ukb-wes-az-00014727" = "DEFA1",
    "ukb-wes-az-00014728" = "DEFB103A", "ukb-wes-az-00014729" = "DEFB104A", "ukb-wes-az-00014734" = "DEFB4A",
    "ukb-wes-az-00014817" = "EBI3"
  )
  studies_processed_file <- file.path(version_results_dir, "studies_processed.tsv.gz")
  backup_file <- file.path(version_results_dir, "studies_processed_pre_az_gene_fix.tsv.gz")
  patched_file <- file.path(version_results_dir, "studies_processed_patched.tsv.gz")

  studies_processed <- vroom::vroom(
    studies_processed_file,
    delim = "\t",
    col_types = vroom::cols(.default = "c"),
    na = character(),
    quote = "",
    trim_ws = FALSE,
    show_col_types = FALSE
  )
  to_fix <- which(studies_processed$study_name %in% names(correct_genes) & studies_processed$gene == "FAM172A")
  new_genes <- unname(correct_genes[studies_processed$study_name[to_fix]])
  message(glue::glue("{ifelse(dry_run, 'Dry run: would fix', 'Fixing')} {length(to_fix)} genes"))
  print(dplyr::tibble(trait_name = studies_processed$trait_name[to_fix], new_gene = new_genes), n = Inf)
  if (dry_run || length(to_fix) == 0) {
    return(invisible(NULL))
  }

  studies_processed$gene[to_fix] <- new_genes
  vroom::vroom_write(studies_processed, patched_file, delim = "\t", quote = "none", escape = "none", na = "NA")
  if (!file.exists(backup_file)) {
    file.copy(studies_processed_file, backup_file, copy.date = TRUE)
  }
  file.rename(patched_file, studies_processed_file)
  message(glue::glue("Fixed {studies_processed_file} (original kept as {backup_file})"))
  return(invisible(NULL))
}


# One-off (Dec 2026): some imputed files were cut short when a bulk rewrite of them was stopped (Nov 2024, Jul 2025,
# Oct 2025 and Jan 2026), so create_db logs "gzip: <file>: unexpected end of file" for them. For every imputed file with
# that error in snakemake_log, this deletes the file and its finemapped files, and removes the study from the LD block's
# imputed_studies.tsv and finemapped_studies.tsv, so the next run imputes and finemaps it again from its standardised
# file. Files that are no longer corrupt, or whose standardised file is not intact, are left as they are.
# Every removed row is written to pipeline_metadata/. Coloc keeps existing pairs, so run
# remove_coloc_pairs_of_removed_imputations() on the logged rows afterwards, or the studies' old pairs are reused.
# Run with dry_run = TRUE first, and only while the pipeline is not running.
remove_corrupt_imputations_in_log <- function(
  snakemake_log = glue::glue("{pipeline_metadata_dir}logs/snakemake.log"),
  dry_run = TRUE,
  mc.cores = 20
) {
  read_as_text <- function(file) {
    return(vroom::vroom(
      file,
      delim = "\t",
      col_types = vroom::cols(.default = "c"),
      na = character(),
      quote = "",
      trim_ws = FALSE,
      show_col_types = FALSE
    ))
  }
  is_intact <- function(file) {
    return(file.exists(file) && system2("gzip", c("-t", shQuote(file)), stderr = FALSE) == 0)
  }

  error_pattern <- "^gzip: (.*/imputed/.*\\.tsv\\.gz): unexpected end of file$"
  log_lines <- readLines(snakemake_log, warn = FALSE)
  files <- unique(sub(error_pattern, "\\1", grep(error_pattern, log_lines, value = TRUE)))

  corrupt <- lapply(files, function(file) {
    standardised_file <- sub("/imputed/", "/standardised/", file, fixed = TRUE)
    if (!file.exists(file) || is_intact(file)) {
      message(glue::glue("No longer corrupt, leaving as is: {file}"))
      return(NULL)
    }
    if (!is_intact(standardised_file)) {
      message(glue::glue("Can't be imputed again without {standardised_file}, leaving as is: {file}"))
      return(NULL)
    }
    study_dir <- dirname(dirname(file))
    extracted_snps <- read_as_text(file.path(study_dir, "extracted_snps.tsv"))
    ld_block <- unique(extracted_snps$ld_block[basename(extracted_snps$file) == basename(file)])
    if (length(ld_block) != 1) {
      stop(glue::glue("Found {length(ld_block)} LD blocks for {file}"))
    }
    return(data.frame(study = basename(study_dir), study_dir = study_dir, file = file, ld_block = ld_block))
  }) |> dplyr::bind_rows()
  message(glue::glue("{length(files)} corrupt imputed files in {snakemake_log}, {nrow(corrupt)} to remove"))
  if (nrow(corrupt) == 0) {
    return(invisible(NULL))
  }

  removed <- parallel::mclapply(split(corrupt, corrupt$ld_block), mc.cores = mc.cores, function(corrupt_in_block) {
    ld_block <- corrupt_in_block$ld_block[1]
    paths <- ld_block_file_paths(ld_block)
    removed_rows <- lapply(c("imputed_studies", "finemapped_studies"), function(table) {
      rows <- read_as_text(paths[[table]])
      to_remove <- rows$study %in% corrupt_in_block$study
      if (!dry_run && any(to_remove)) {
        # written to a temporary file first, so stopping this can't cut the table short
        temp_file <- paste0(paths[[table]], "_tmp")
        vroom::vroom_write(rows[!to_remove, ], temp_file, quote = "none", escape = "none")
        file.rename(temp_file, paths[[table]])
      }
      return(dplyr::mutate(rows[to_remove, ], table = table, .before = 1))
    }) |> dplyr::bind_rows()

    finemapped_files <- Sys.glob(glue::glue(
      "{corrupt_in_block$study_dir}/finemapped/{flattened_ld_block_name(ld_block)}_*"
    ))
    if (!dry_run) {
      file.remove(c(corrupt_in_block$file, finemapped_files))
    }
    return(list(rows = removed_rows, files = c(corrupt_in_block$file, finemapped_files)))
  })

  failed <- vapply(removed, inherits, logical(1), what = "try-error")
  removed_rows <- lapply(removed[!failed], function(block) block$rows) |> dplyr::bind_rows()
  removed_files <- unlist(lapply(removed[!failed], function(block) block$files))
  run_type <- ifelse(dry_run, "dry_run", "log")
  log_prefix <- glue::glue("{pipeline_metadata_dir}corrupt_imputations_{run_type}_{format(Sys.time(), '%Y%m%d_%H%M')}")
  vroom::vroom_write(removed_rows, glue::glue("{log_prefix}_rows.tsv"))
  writeLines(removed_files, glue::glue("{log_prefix}_files.txt"))
  message(glue::glue(
    "{ifelse(dry_run, 'Dry run: would remove', 'Removed')} {sum(removed_rows$table == 'imputed_studies')} imputed and ",
    "{sum(removed_rows$table == 'finemapped_studies')} finemapped rows, and {length(removed_files)} files, in ",
    "{sum(!failed)} LD blocks. Logs: {log_prefix}_*"
  ))
  if (any(failed)) {
    stop(glue::glue("{sum(failed)} LD blocks failed: {paste(names(removed)[failed], collapse = ', ')}"))
  }
  return(invisible(removed_rows))
}


# One-off (Dec 2026): removes the coloc pairs of the studies that remove_corrupt_imputations_in_log() removed from
# their LD blocks' coloc_pairwise_results.tsv.gz, so the next run calculates them again from the new finemapped results.
# removed_rows_file is that function's corrupt_imputations_log_<time>_rows.tsv. Pairs are matched on unique_study_id, as
# pairs that could not be compared have no study_a and study_b. The files are filtered as a stream, as they hold up to
# tens of millions of pairs, so the pairs that are kept are unchanged. The removed pairs are written to
# pipeline_metadata/. Run with dry_run = TRUE first, and only while the pipeline is not running.
remove_coloc_pairs_of_removed_imputations <- function(removed_rows_file, dry_run = TRUE, mc.cores = 32) {
  removed_studies <- vroom::vroom(
    removed_rows_file,
    col_types = vroom::cols(.default = "c"),
    show_col_types = FALSE
  ) |>
    dplyr::distinct(study, ld_block)
  ld_blocks <- unique(removed_studies$ld_block)
  coloc_files <- vapply(ld_blocks, function(ld_block) ld_block_file_paths(ld_block)$coloc_pairwise, character(1))
  # largest first, so the slowest files don't start last
  coloc_files <- sort(file.size(coloc_files) |> stats::setNames(coloc_files), decreasing = TRUE) |> names()

  # unique_study_id is {study}_{ld_block}_{finemap number}
  awk_program <- paste(
    "NR == FNR {ids[$1]; next}",
    "FNR == 1 {for (i = 1; i <= NF; i++) {",
    "if ($i == \"unique_study_a\") a = i; if ($i == \"unique_study_b\") b = i};",
    "if (!a || !b) exit 1; print; print > removed_file; next}",
    "{id_a = $a; id_b = $b; sub(/_[0-9]+$/, \"\", id_a); sub(/_[0-9]+$/, \"\", id_b)}",
    "(id_a in ids) || (id_b in ids) {print > removed_file; next}",
    "{print}"
  )
  ids_file <- tempfile(fileext = ".txt")
  writeLines(paste(removed_studies$study, removed_studies$ld_block, sep = "_"), ids_file)

  removed <- parallel::mclapply(coloc_files, mc.cores = mc.cores, mc.preschedule = FALSE, function(coloc_file) {
    removed_file <- tempfile(fileext = ".tsv")
    temp_file <- paste0(coloc_file, "_tmp")
    filter_command <- paste(
      "gzip -dc", shQuote(coloc_file),
      "| awk -F '\\t' -v", shQuote(paste0("removed_file=", removed_file)), shQuote(awk_program), shQuote(ids_file), "-",
      ifelse(dry_run, "> /dev/null", paste("| gzip >", shQuote(temp_file)))
    )
    # pipefail, so a file that can't be fully read or written is never swapped in
    if (system(paste("bash -o pipefail -c", shQuote(filter_command))) != 0) {
      unlink(temp_file)
      stop(glue::glue("Could not filter {coloc_file}, leaving it as is"))
    }
    removed_pairs <- vroom::vroom(
      removed_file,
      delim = "\t",
      col_types = vroom::cols(.default = "c"),
      na = character(),
      altrep = FALSE,
      show_col_types = FALSE
    )
    unlink(removed_file)
    if (!dry_run && nrow(removed_pairs) > 0) {
      file.rename(temp_file, coloc_file)
    }
    unlink(temp_file)
    return(removed_pairs)
  })
  unlink(ids_file)

  failed <- vapply(removed, inherits, logical(1), what = "try-error")
  removed_pairs <- dplyr::bind_rows(removed[!failed])
  run_type <- ifelse(dry_run, "dry_run", "log")
  log_file <- glue::glue(
    "{pipeline_metadata_dir}corrupt_imputations_coloc_pairs_{run_type}_{format(Sys.time(), '%Y%m%d_%H%M')}.tsv.gz"
  )
  vroom::vroom_write(removed_pairs, log_file)
  message(glue::glue(
    "{ifelse(dry_run, 'Dry run: would remove', 'Removed')} {nrow(removed_pairs)} coloc pairs of ",
    "{nrow(removed_studies)} studies in {sum(!failed)} LD blocks. Log: {log_file}"
  ))
  if (any(failed)) {
    stop(glue::glue("{sum(failed)} files failed: {paste(coloc_files[failed], collapse = ', ')}"))
  }
  return(invisible(removed_pairs))
}


dedupe_studies_processed()
