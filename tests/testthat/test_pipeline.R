library(testthat)

setwd("../../")
source("pipeline_steps/constants.R")
source("pipeline_steps/gwas_calculations.R")

# If you want to add more data to this test pipeline
# smr --beqtl-summary /some/besd_file  --extract-probe probe.list  --query 1 --make-besd --out subset_of_besd_file
# where probe.list has the format:

total_studies_to_process <- 10
total_studies_processed <- 7
# test-height-rare (the rare half of test-height) shares test-height's trait
total_traits_processed <- 6
ld_blocks <- vroom::vroom("tests/data/ld_blocks.tsv", show_col_types = FALSE)
ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop)
coloc_block <- "EUR/1/1170341-1730405"
rare_result_block <- "EUR/1/1730405-3355587"

test_that("Identify studies to process", {
  output <- system(glue::glue("Rscript pipeline_steps/identify_studies_to_process.R"),
    wait = TRUE,
    intern = TRUE,
    ignore.stdout = FALSE,
    ignore.stderr = FALSE
  )
  has_errors <- grepl("error", output, ignore.case = TRUE)
  print(has_errors)
  expect_false(any(has_errors), info = "Identify studies to process should not contain errors")

  studies_to_process_file <- glue::glue("{pipeline_metadata_dir}/studies_to_process.tsv")
  expect_true(file.exists(studies_to_process_file), info = "Studies to process file should exist")
  studies_to_process <- vroom::vroom(studies_to_process_file, show_col_types = FALSE)
  expect_equal(
    nrow(studies_to_process),
    total_studies_to_process,
    info = "Studies to process file should have {total_studies_to_process} studies"
  )
})

test_that("Pipeline execution and file validation", {
  snakemake_log <- glue::glue("{data_dir}pipeline_metadata/logs/snakemake.log")
  system(glue::glue("snakemake --profile ./ > {snakemake_log} 2>&1"), wait = TRUE)
  output <- readLines(snakemake_log)
  has_errors <- grepl("error", output, ignore.case = TRUE)
  if (any(has_errors)) {
    error_file <- glue::glue("{data_dir}pipeline_metadata/logs/snakemake_error.log")
    writeLines(output, error_file)
    print(glue::glue("Errors written to {error_file}"))
    stop()
  }
  expect_false(any(has_errors), info = "Pipeline execution should not contain errors")

  expected_static_web_files <- list(
    opengwas_ids_file = glue::glue("{static_web_dir}opengwas_ids.json"),
    phenotype_id_map_file = glue::glue("{static_web_dir}phenotype_id_map.json"),
    robots_txt_file = glue::glue("{static_web_dir}robots.txt"),
    sitemap_xml_file = glue::glue("{static_web_dir}sitemap.xml"),
    pipeline_summary_file = glue::glue("{static_web_dir}pipeline_summary.html")
  )

  expected_tsv_files <- list(
    studies_file = file.path(current_results_dir, "studies_processed.tsv.gz"),
    traits_file = file.path(current_results_dir, "traits_processed.tsv.gz"),
    study_extractions_file = file.path(current_results_dir, "study_extractions.tsv.gz"),
    coloc_clustered_results_file = file.path(current_results_dir, "coloc_clustered_results.tsv.gz"),
    coloc_pairwise_results_file = file.path(current_results_dir, "coloc_pairwise_results.tsv.gz"),
    rare_results_file = file.path(current_results_dir, "rare_results.tsv.gz")
  )

  expected_db_files <- list(
    studies_db_file = file.path(current_results_dir, "studies.db"),
    associations_db_file = file.path(current_results_dir, "associations.db"),
    coloc_pairs_full_db_file = file.path(current_results_dir, "coloc_pairs_full.db"),
    coloc_pairs_significant_db_file = file.path(current_results_dir, "coloc_pairs.db"),
    ld_db_file = file.path(current_results_dir, "ld.db"),
    gwas_upload_db_file = file.path(current_results_dir, "gwas_upload.db")
  )

  test_that("Main result files are created", {
    for (file_path in expected_tsv_files) {
      expect_true(file.exists(file_path), info = glue::glue("File should exist: {file_path}"))

      file_size <- file.size(file_path)
      expect_true(file_size > 0, info = glue::glue("File should not be empty: {file_path}"))
    }
  })

  test_that("traits_processed and studies_processed are valid", {
    expect_true(
      file.exists(expected_tsv_files$traits_file),
      info = glue::glue("File should exist: {expected_tsv_files$traits_file}")
    )
    expect_true(
      file.size(expected_tsv_files$traits_file) > 0,
      info = glue::glue("File should not be empty: {expected_tsv_files$traits_file}")
    )

    expect_true(
      file.exists(expected_tsv_files$studies_file),
      info = glue::glue("File should exist: {expected_tsv_files$studies_file}")
    )
    expect_true(
      file.size(expected_tsv_files$studies_file) > 0,
      info = glue::glue("File should not be empty: {expected_tsv_files$studies_file}")
    )

    studies <- vroom::vroom(expected_tsv_files$studies_file, show_col_types = FALSE)
    traits <- vroom::vroom(expected_tsv_files$traits_file, show_col_types = FALSE)

    expect_true(nrow(studies) > 0, info = "Should have at least one study")
    expect_true(all(studies$trait %in% traits$study_name), info = "All studies' traits should be in traits_processed")
    expect_equal(nrow(studies), total_studies_processed, info = "Should have {total_studies_processed} studies")
    expect_equal(nrow(traits), total_traits_processed, info = "Should have {total_traits_processed} traits")
    rare_half <- studies[studies$study_name == "test-height-rare", ]
    expect_equal(rare_half$trait, "test-height", info = "The rare half should share its GWAS's trait")
    expect_equal(rare_half$variant_type, variant_types$rare_wgs)

    joined_studies_traits <- dplyr::inner_join(studies, traits, by = c("trait" = "study_name"))
    expect_true(
      nrow(joined_studies_traits) == nrow(studies) && nrow(joined_studies_traits) > 0,
      info = "All studies should have an associated trait"
    )

    sapply(joined_studies_traits$extracted_location, function(extracted_location) {
      expect_true(
        dir.exists(extracted_location),
        info = glue::glue("Extracted location should exist: {extracted_location}")
      )
      extracted_dirs <- list.dirs(extracted_location, full.names = TRUE)
      return()
    })


    expect_true(all(studies$data_type %in% names(data_types)), info = "All data_type values should be valid")
    expect_true(all(studies$variant_type %in% names(variant_types)), info = "All variant_type values should be valid")
    expect_true(all(studies$ancestry %in% names(ancestry_map)), info = "All ancestry values should be valid")
    expect_true(all(studies$sample_size > 0, na.rm = TRUE), info = "All sample sizes should be positive")
    expect_true(nrow(studies) > 0, info = "Should have at least one study")
  })

  test_that("study_extractions are valid", {
    expect_true(
      file.exists(expected_tsv_files$study_extractions_file),
      info = glue::glue("File should exist: {expected_tsv_files$study_extractions_file}")
    )
    expect_true(
      file.size(expected_tsv_files$study_extractions_file) > 0,
      info = glue::glue("File should not be empty: {expected_tsv_files$study_extractions_file}")
    )

    studies <- vroom::vroom(expected_tsv_files$studies_file, show_col_types = FALSE)
    extractions <- vroom::vroom(expected_tsv_files$study_extractions_file, show_col_types = FALSE)
    expect_true(all(extractions$study %in% studies$study_name), info = "All studies should be in study_extractions")

    common_extractions <- dplyr::left_join(extractions, studies, by = c("study" = "study_name")) |>
      dplyr::filter(variant_type == variant_types$common)
    lapply(seq_len(nrow(common_extractions)), function(i) {
      extraction <- common_extractions[i, ]
      error_msg <- glue::glue("Min p value should be less than {lowest_p_value_threshold}: {extraction$min_p}")
      expect_true(file.exists(extraction$file), info = glue::glue("Extracted file should exist: {extraction$file}"))
      expect_true(
        file.size(extraction$file) > 0,
        info = glue::glue("Extracted file should not be empty: {extraction$file}")
      )
      extracted_snps <- vroom::vroom(extraction$file, show_col_types = FALSE)
      expect_true(nrow(extracted_snps) > 0, info = glue::glue("Extracted file should not be empty: {extraction$file}"))
      expected_columns <- c("SNP", "CHR", "BP", "BETA", "SE", "EAF", "IMPUTED", "LBF")
      expect_true(
        all(expected_columns %in% colnames(extracted_snps)),
        info = glue::glue("Extracted file should have all columns present: {extraction$file}")
      )
      expect_true(
        file.exists(extraction$svg_file),
        info = glue::glue("Extracted file should exist: {extraction$svg_file}")
      )
      expect_true(
        file.size(extraction$svg_file) > 0,
        info = glue::glue("Extracted file should not be empty: {extraction$svg_file}")
      )
      expect_true(
        file.exists(extraction$file_with_lbfs),
        info = glue::glue("Extracted file should exist: {extraction$file_with_lbfs}")
      )
      expect_true(
        file.size(extraction$file_with_lbfs) > 0,
        info = glue::glue("Extracted file should not be empty: {extraction$file_with_lbfs}")
      )
      extracted_snps_with_lbfs <- vroom::vroom(extraction$file_with_lbfs, show_col_types = FALSE)
      expect_true(
        any(grepl("^LBF_\\d+$", colnames(extracted_snps_with_lbfs))),
        info = glue::glue("Extracted file should have at least one LBF_* column: {extraction$file_with_lbfs}")
      )
      return()
    })
  })

  test_that("LD Block directories contain expected files", {
    coloc_block_dir <- glue::glue("{ld_block_data_dir}{coloc_block}")
    expect_true(dir.exists(coloc_block_dir), info = glue::glue("LD block directory should exist: {coloc_block_dir}"))
    names <- ld_block_file_basenames()
    expected_common_files <- c(
      names$extracted_studies,
      names$standardised_studies,
      names$imputed_studies,
      names$finemapped_studies,
      names$coloc_pairwise,
      names$clustered
    )

    for (file_name in expected_common_files) {
      file_path <- file.path(coloc_block_dir, file_name)
      expect_true(file.exists(file_path), info = glue::glue("File should exist: {file_path}"))
      expect_true(file.size(file_path) > 0, info = glue::glue("File should not be empty: {file_path}"))
    }

    rare_block_dir <- glue::glue("{ld_block_data_dir}{rare_result_block}")
    expect_true(dir.exists(rare_block_dir), info = glue::glue("LD block directory should exist: {rare_block_dir}"))
    expected_rare_files <- c(
      "extracted_studies.tsv",
      "standardised_studies.tsv",
      "compare_rare_results.tsv",
      "compare_rare_cached_studies.tsv"
    )
    for (file_name in expected_rare_files) {
      file_path <- file.path(rare_block_dir, file_name)
      expect_true(file.exists(file_path), info = glue::glue("File should exist: {file_path}"))
      expect_true(file.size(file_path) > 0, info = glue::glue("File should not be empty: {file_path}"))
    }
  })

  test_that("Study directory data is properly structured", {
    studies <- vroom::vroom(expected_tsv_files$studies_file, show_col_types = FALSE)
    for (i in seq_len(nrow(studies))) {
      study <- studies[i, ]
      study_dir <- study$extracted_location
      expected_dirs <- c(
        "extracted",
        "standardised",
        "imputed",
        "finemapped"
      )
      if (study$data_type == data_types$phenotype) {
        expected_dirs <- c(expected_dirs, "svgs")
      }
      for (dir_name in expected_dirs) {
        dir_path <- file.path(study_dir, dir_name)
        expect_true(dir.exists(dir_path), info = glue::glue("Directory should exist: {dir_path}"))
      }
      extracted_snps <- vroom::vroom(file.path(study_dir, "extracted_snps.tsv"), show_col_types = FALSE)
      for (j in seq_len(nrow(extracted_snps))) {
        file <- extracted_snps$file[j]
        expect_true(file.exists(file), info = glue::glue("File should exist: {file}"))
        expect_true(file.size(file) > 0, info = glue::glue("File should not be empty: {file}"))
      }
      files_in_extracted_dir <- list.files(file.path(study_dir, "extracted"), full.names = TRUE)
      expect_true(
        nrow(extracted_snps) == length(files_in_extracted_dir),
        info = glue::glue("Extracted SNPs file should not be empty")
      )
    }
  })

  test_that("LD blocks below a study's p value threshold are imputed, but not finemapped", {
    names <- ld_block_file_basenames()
    studies <- vroom::vroom(expected_tsv_files$studies_file, show_col_types = FALSE)
    extractions <- vroom::vroom(expected_tsv_files$study_extractions_file, show_col_types = FALSE)

    below_threshold <- lapply(ld_info$ld_block_data, function(block_dir) {
      extracted_file <- file.path(block_dir, names$extracted_studies)
      if (!file.exists(extracted_file)) {
        return(NULL)
      }
      extracted <- vroom::vroom(extracted_file, show_col_types = FALSE) |>
        dplyr::select(study, ld_block, passes_p_value_threshold)
      return(dplyr::filter(extracted, !passes_p_value_threshold))
    }) |>
      dplyr::bind_rows()

    expect_true(nrow(below_threshold) > 0, info = "Some phenotype LD blocks should be below their p value threshold")
    below_threshold_data_types <- studies$data_type[match(below_threshold$study, studies$study_name)]
    expect_true(
      all(below_threshold_data_types %in% non_qtl_data_types),
      info = "Only non-QTL studies extract every LD block"
    )

    imputed <- logical(nrow(below_threshold))
    for (i in seq_len(nrow(below_threshold))) {
      study <- below_threshold$study[i]
      block_dir <- file.path(ld_block_data_dir, below_threshold$ld_block[i])
      imputed_file <- file.path(block_dir, names$imputed_studies)
      if (file.exists(imputed_file)) {
        imputed[i] <- study %in% vroom::vroom(imputed_file, show_col_types = FALSE)$study
      }
      finemapped_file <- file.path(block_dir, names$finemapped_studies)
      if (file.exists(finemapped_file)) {
        finemapped <- vroom::vroom(finemapped_file, show_col_types = FALSE)
        expect_false(study %in% finemapped$study, info = glue::glue("{study} should not be finemapped in {block_dir}"))
      }
      expect_false(
        any(extractions$study == study & extractions$ld_block == below_threshold$ld_block[i]),
        info = glue::glue("{study} should not have a study extraction in {block_dir}")
      )
    }
    expect_true(any(imputed), info = "LD blocks below the p value threshold should be imputed")
  })

  test_that("Coloc results are valid", {
    clustered_results_file <- file.path(
      ld_block_data_dir, coloc_block, ld_block_file_basenames()$clustered
    )
    pairwise_results_file <- file.path(
      ld_block_data_dir, coloc_block, ld_block_file_basenames()$coloc_pairwise
    )
    expect_true(file.exists(clustered_results_file), info = glue::glue("File should exist: {clustered_results_file}"))
    expect_true(file.exists(pairwise_results_file), info = glue::glue("File should exist: {pairwise_results_file}"))

    clustered_results <- vroom::vroom(clustered_results_file, show_col_types = FALSE)
    pairwise_results <- vroom::vroom(pairwise_results_file, show_col_types = FALSE)

    expect_true(nrow(clustered_results) > 0, info = "Clustered results should not be empty")
  })

  test_that("Rare results are valid", {
    expect_true(
      file.exists(expected_tsv_files$rare_results_file),
      info = glue::glue("File should exist: {expected_tsv_files$rare_results_file}")
    )
    rare_results <- vroom::vroom(expected_tsv_files$rare_results_file, show_col_types = FALSE)
    expect_true(nrow(rare_results) > 0, info = "Rare results should not be empty")
  })

  test_that("Static web files are ready", {
    expect_true(
      file.exists(expected_static_web_files$pipeline_summary_file),
      info = glue::glue("File should exist: {expected_static_web_files$pipeline_summary_file}")
    )
    expect_true(
      file.size(expected_static_web_files$pipeline_summary_file) > 0,
      info = glue::glue("File should not be empty: {expected_static_web_files$pipeline_summary_file}")
    )
    expect_true(
      file.exists(expected_static_web_files$opengwas_ids_file),
      info = glue::glue("File should exist: {expected_static_web_files$opengwas_ids_file}")
    )
    expect_true(
      file.size(expected_static_web_files$opengwas_ids_file) > 0,
      info = glue::glue("File should not be empty: {expected_static_web_files$opengwas_ids_file}")
    )
  })

  test_that("DB files are valid", {
    source("pipeline_steps/database_definitions.R")
    expect_true(
      file.exists(expected_db_files$studies_db_file),
      info = glue::glue("File should exist: {expected_db_files$studies_db_file}")
    )
    expect_true(
      file.size(expected_db_files$studies_db_file) > 0,
      info = glue::glue("File should not be empty: {expected_db_files$studies_db_file}")
    )
    studies_conn <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), expected_db_files$studies_db_file)
    # trait_duplicates and trait_proxy_groups are loaded from a curated file in trait_cleaning/,
    # which the test data doesn't have
    for (table in studies_db[!names(studies_db) %in% c("trait_duplicates", "trait_proxy_groups")]) {
      table_data <- DBI::dbGetQuery(studies_conn, glue::glue("SELECT count(*) as count FROM {table$name}"))
      expect_true(table_data$count > 0, info = glue::glue("Table should not be empty: {table$name}"))
    }
    for (table in additional_studies_tables) {
      table_data <- DBI::dbGetQuery(studies_conn, glue::glue("SELECT count(*) as count FROM {table$name}"))
      expect_true(table_data$count > 0, info = glue::glue("Table should not be empty: {table$name}"))
    }
    ld_conn <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), expected_db_files$ld_db_file)
    table_data <- DBI::dbGetQuery(ld_conn, glue::glue("SELECT count(*) as count FROM {ld_table$name}"))
    expect_true(table_data$count > 0, info = glue::glue("Table should not be empty: {ld_table$name}"))

    coloc_pairs_full_conn <- duckdb::dbConnect(
      duckdb::duckdb(shared_home = TRUE), expected_db_files$coloc_pairs_full_db_file
    )
    table_data <- DBI::dbGetQuery(
      coloc_pairs_full_conn,
      glue::glue("SELECT count(*) as count FROM {coloc_pairs_full_table$name}")
    )
    expect_true(table_data$count > 0, info = glue::glue("Table should not be empty: {coloc_pairs_full_table$name}"))

    coloc_pairs_significant_conn <- duckdb::dbConnect(
      duckdb::duckdb(shared_home = TRUE),
      expected_db_files$coloc_pairs_significant_db_file
    )
    table_data <- DBI::dbGetQuery(
      coloc_pairs_significant_conn,
      glue::glue("SELECT count(*) as count FROM {coloc_pairs_significant_table$name}")
    )
    expect_true(
      table_data$count > 0,
      info = glue::glue("Table should not be empty: {coloc_pairs_significant_table$name}")
    )

    # the rare half of test-height is linked to test-height's trait, and is in a rare result
    rare_half <- DBI::dbGetQuery(studies_conn, "SELECT studies.id, traits.pipeline_id FROM studies
      JOIN traits ON studies.trait_id = traits.id WHERE studies.study_name = 'test-height-rare'")
    expect_equal(rare_half$pipeline_id, "test-height", info = "test-height-rare should have test-height's trait")
    rare_half_results <- DBI::dbGetQuery(
      studies_conn,
      glue::glue("SELECT count(*) AS count FROM rare_results WHERE study_id = {rare_half$id}")
    )
    expect_true(rare_half_results$count > 0, info = "test-height-rare should be in a rare result")

    snakemake_log <- readLines(glue::glue("{data_dir}pipeline_metadata/logs/snakemake.log"))
    expect_true(
      any(grepl("compiled SNPs are not annotated yet", snakemake_log)),
      info = "annotate_new_variants.R should have run before create_db"
    )

    gwas_upload_conn <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), expected_db_files$gwas_upload_db_file)
    for (table in gwas_upload_db) {
      table_data <- DBI::dbGetQuery(gwas_upload_conn, glue::glue("SELECT count(*) as count FROM {table$name}"))
      expect_true(table_data$count == 0, info = glue::glue("Table should be empty"))
    }
  })
})

test_that("Finemapping lead SNP choice is not broken by p-value underflow", {
  # LBF and SE values from a real affected credible set (EUR/10/109285213-113568394_1),
  # where several SNPs' LBF-based p-values underflowed to the same value and the
  # p-value-based lead SNP choice was arbitrary. The lead SNP must instead be
  # chosen with log-scale p-values, which never tie
  lbfs <- c(714.7754127384859, 736.2308094843228, 1029.8294202144846, 2437.6030432562670)
  ses <- c(0.0041, 0.0041, 0.0037, 0.0037)

  log_p_values <- convert_lbf_to_log_p_value(lbfs, ses)
  p_values <- convert_lbf_to_p_value(lbfs, ses)

  # log p-values stay finite and distinct where p-values underflow to ties
  expect_true(all(is.finite(log_p_values)))
  expect_equal(0L, anyDuplicated(log_p_values))
  expect_true(anyDuplicated(p_values) > 0 || all(p_values > 0))

  # the strongest SNP wins the which.min lead SNP selection
  expect_equal(4, which.min(log_p_values))

  # min_p stored in finemapped_studies.tsv stays a valid p-value
  min_p <- exp(min(log_p_values))
  expect_true(min_p >= 0 && min_p <= 1)

  # consistent with the p-value version where no underflow occurs
  moderate_lbfs <- c(0, 5, 10, 20)
  moderate_log_p_values <- convert_lbf_to_log_p_value(moderate_lbfs, ses)
  moderate_p_values <- convert_lbf_to_p_value(moderate_lbfs, ses)
  expect_equal(moderate_p_values, exp(moderate_log_p_values))
  expect_equal(
    moderate_p_values < lowest_p_value_threshold,
    moderate_log_p_values < log(lowest_p_value_threshold)
  )
})
