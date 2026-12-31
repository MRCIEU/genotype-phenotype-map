withr::with_dir(pipeline_steps_dir, source("database_definitions.R"))

db_names <- c(
  "studies", "associations_full", "associations_specific", "coloc_pairs_full",
  "coloc_pairs_significant", "ld", "gwas_upload"
)
db_file_names <- c(
  studies = "studies.db", associations_full = "associations_full.db", associations_specific = "associations.db",
  coloc_pairs_full = "coloc_pairs_full.db", coloc_pairs_significant = "coloc_pairs.db", ld = "ld.db",
  gwas_upload = "gwas_upload.db"
)
result_names <- c(
  "studies_processed", "traits_processed", "study_extractions",
  "coloc_clustered_results", "coloc_pairwise_results", "rare_results"
)
latest_studies_db <- file.path(latest_results_dir, "studies.db")

# The compiled results of a real e2e run, and the LD block / study files they point to
local_block()
for (sub_dir in c("ld_blocks", "study")) {
  file.copy(
    list.files(fixture_path("create_db/data", sub_dir), full.names = TRUE),
    file.path(data_dir, sub_dir),
    recursive = TRUE
  )
}

read_fixture_results <- function(name) {
  return(read_tsv(
    fixture_path("create_db/results", paste0(name, ".tsv.gz")),
    col_types = vroom::cols(.default = "c")
  ))
}

#' Copies the compiled results into a fresh results dir, applying any edits (a named list of functions)
prepare_results <- function(scenario, edits = list()) {
  scenario_dir <- file.path(results_dir, paste0("create_db_", scenario))
  unlink(scenario_dir, recursive = TRUE)
  dir.create(scenario_dir, recursive = TRUE)
  for (name in result_names) {
    results <- read_fixture_results(name)
    if (!is.null(edits[[name]])) results <- edits[[name]](results)
    vroom::vroom_write(results, file.path(scenario_dir, paste0(name, ".tsv.gz")), na = "NA")
  }
  return(scenario_dir)
}

db_path <- function(scenario_dir, name) {
  return(file.path(scenario_dir, db_file_names[[name]]))
}

run_create_db <- function(scenario_dir, ...) {
  db_args <- unlist(lapply(db_names, function(name) {
    return(c(paste0("--", name, "_db_file"), db_path(scenario_dir, name)))
  }))
  return(run_step(
    "create_db_from_results.R",
    "--results_dir", scenario_dir,
    db_args,
    "--completed_output_file", file.path(scenario_dir, "create_dbs_done"),
    "--map_version", "test-version",
    ...
  ))
}

db_query <- function(db_file, sql) {
  conn <- duckdb::dbConnect(duckdb::duckdb(), db_file, read_only = TRUE)
  on.exit(DBI::dbDisconnect(conn, shutdown = TRUE))
  return(DBI::dbGetQuery(conn, sql))
}

unlink(latest_studies_db)
baseline_dir <- prepare_results("baseline")
baseline_result <- run_create_db(baseline_dir)
baseline_studies_db <- db_path(baseline_dir, "studies")

test_that("create_db: all DBs are created from the compiled results", {
  expect_step_succeeded(baseline_result, file.path(baseline_dir, "create_dbs_done"))
  for (name in db_names) {
    expect_true(file.exists(db_path(baseline_dir, name)), info = name)
  }

  tables <- db_query(baseline_studies_db, "SELECT table_name FROM information_schema.tables")$table_name
  expected_tables <- c(
    vapply(studies_db, function(table) table$name, character(1)),
    vapply(additional_studies_tables, function(table) table$name, character(1))
  )
  expect_true(all(expected_tables %in% tables))

  for (table in gwas_upload_db) {
    count <- db_query(db_path(baseline_dir, "gwas_upload"), glue::glue("SELECT count(*) AS n FROM {table$name}"))$n
    expect_equal(count, 0, info = table$name)
  }
})

test_that("create_db: the map version is recorded in the studies DB", {
  gpmap_version <- db_query(baseline_studies_db, "SELECT * FROM gpmap_version")
  expect_equal(nrow(gpmap_version), 1)
  expect_equal(gpmap_version$map_version, "test-version")
})

test_that("create_db: studies without any extractions are left out", {
  studies <- db_query(baseline_studies_db, "SELECT * FROM studies")
  expect_equal(nrow(studies), 5)
  expect_false("test-height" %in% studies$study_name)
  traits <- db_query(baseline_studies_db, "SELECT * FROM traits")
  expect_equal(sort(traits$id), sort(studies$trait_id))
})

test_that("create_db: every foreign key in the studies DB resolves", {
  ids <- function(table) db_query(baseline_studies_db, glue::glue("SELECT id FROM {table}"))$id
  study_ids <- ids("studies")
  variant_ids <- ids("variant_annotations")
  ld_block_ids <- ids("ld_blocks")
  extraction_ids <- ids("study_extractions")

  study_extractions <- db_query(baseline_studies_db, "SELECT * FROM study_extractions")
  expect_equal(nrow(study_extractions), 6)
  expect_true(all(study_extractions$study_id %in% study_ids))
  expect_true(all(study_extractions$variant_id %in% variant_ids))
  expect_true(all(study_extractions$ld_block_id %in% ld_block_ids))
  # extraction, svg and LBF file paths are stored relative to DATA_DIR
  expect_false(any(startsWith(study_extractions$file, "/")))
  expect_false(any(startsWith(na.omit(study_extractions$svg_file), "/")))
  expect_false(any(startsWith(na.omit(study_extractions$file_with_lbfs), "/")))

  coloc_groups <- db_query(baseline_studies_db, "SELECT * FROM coloc_groups")
  expect_equal(nrow(coloc_groups), 3)
  expect_equal(length(unique(coloc_groups$coloc_group_id)), 1)
  expect_true(all(coloc_groups$study_extraction_id %in% extraction_ids))
  expect_true(all(coloc_groups$variant_id %in% variant_ids))

  rare_results <- db_query(baseline_studies_db, "SELECT * FROM rare_results")
  expect_equal(nrow(rare_results), 2)
  expect_true(all(rare_results$study_extraction_id %in% extraction_ids))
})

test_that("create_db: coloc pair DBs only hold usable pairs", {
  coloc_pairs_full <- db_query(db_path(baseline_dir, "coloc_pairs_full"), "SELECT * FROM coloc_pairs")
  expect_equal(nrow(coloc_pairs_full), 3)
  expect_false(any(is.na(coloc_pairs_full$h4)))
  coloc_pairs <- db_query(db_path(baseline_dir, "coloc_pairs_significant"), "SELECT * FROM coloc_pairs")
  expect_true(all(coloc_pairs$h4 > posterior_prob_threshold_minimum))
})

test_that("create_db: associations have no missing values", {
  full_tables <- db_query(db_path(baseline_dir, "associations_full"), "SELECT * FROM associations_metadata")
  expect_gte(nrow(full_tables), 1)
  general <- db_query(db_path(baseline_dir, "associations_full"), glue::glue(
    "SELECT * FROM {full_tables$associations_table_name[1]}"
  ))
  specific <- db_query(db_path(baseline_dir, "associations_specific"), "SELECT * FROM associations")
  expect_gt(nrow(general), 0)
  expect_gt(nrow(specific), 0)
  for (associations in list(general, specific)) {
    expect_false(any(is.na(associations[, c("beta", "se", "p", "eaf")])))
  }
})

test_that("create_db: associations match each study's file, whatever its column order or if one is cut short", {
  read_associations <- function(scenario_dir) {
    studies <- db_query(db_path(scenario_dir, "studies"), "SELECT id AS study_id, study_name FROM studies")
    variants <- db_query(
      db_path(scenario_dir, "studies"),
      "SELECT id AS variant_id, snp, flipped FROM variant_annotations"
    )
    full_db <- db_path(scenario_dir, "associations_full")
    full_tables <- db_query(full_db, "SELECT associations_table_name FROM associations_metadata")[[1]]
    general <- lapply(full_tables, \(table) db_query(full_db, glue::glue("SELECT * FROM {table}")))
    specific <- db_query(db_path(scenario_dir, "associations_specific"), "SELECT * FROM associations")
    return(lapply(list(general = dplyr::bind_rows(general), specific = specific), function(associations) {
      return(associations |>
        dplyr::inner_join(studies, by = "study_id") |>
        dplyr::inner_join(variants, by = "variant_id") |>
        dplyr::arrange(study_name, snp))
    }))
  }
  baseline <- read_associations(baseline_dir)

  # the imputed files of every study, and the standardised files of the rare ones
  files <- list.files(extracted_study_dir, recursive = TRUE, full.names = TRUE, pattern = "^EUR_1_.*gz$")
  files <- files[basename(dirname(files)) == "imputed" | grepl("/ukb-wes-bm-[^/]*/standardised/", files)]
  file_rows <- lapply(files, function(file) {
    rows <- read_tsv(file, altrep = FALSE)
    if (!"IMPUTED" %in% names(rows)) rows$IMPUTED <- FALSE
    rows$study_name <- basename(dirname(dirname(file)))
    return(dplyr::select(rows, study_name, SNP, BETA, SE, P, EAF, IMPUTED))
  }) |> dplyr::bind_rows()

  for (associations in baseline) {
    expected <- dplyr::inner_join(associations, file_rows, by = c("study_name", "snp" = "SNP"))
    expect_equal(nrow(expected), nrow(associations))
    expect_equal(expected$beta, ifelse(expected$flipped, -expected$BETA, expected$BETA), tolerance = 1e-6)
    expect_equal(expected$eaf, ifelse(expected$flipped, 1 - expected$EAF, expected$EAF), tolerance = 1e-6)
    expect_equal(expected$se, expected$SE, tolerance = 1e-6)
    expect_equal(expected$p, expected$P)
    expect_equal(expected$imputed, expected$IMPUTED)
  }

  # every study with a value at a colocalising SNP is in the general DB
  clustered <- read_tsv(file.path(baseline_dir, "coloc_clustered_results.tsv.gz"))
  at_clustered_snps <- dplyr::filter(file_rows, SNP %in% clustered$snp & !is.na(BETA + SE + P + EAF))
  expect_gt(nrow(at_clustered_snps), 0)
  expect_equal(nrow(dplyr::anti_join(at_clustered_snps, baseline$general, by = c("study_name", "SNP" = "snp"))), 0)

  # reordered columns in one LD block, and the first file of another LD block cut short after the SNPs it is needed for
  reordered_files <- files[grepl("/qtl-GTEx-.*/imputed/", files)]
  cut_file <- files[grepl("/imputed/EUR_1_2556224.tsv.gz", files)]
  expect_equal(c(length(reordered_files), length(cut_file)), c(2, 1))
  original_copies <- file.path(tempdir(), paste0("original_", seq_len(3), ".tsv.gz"))
  file.copy(c(reordered_files, cut_file), original_copies, overwrite = TRUE)
  withr::defer(file.copy(original_copies, c(reordered_files, cut_file), overwrite = TRUE))

  first_columns <- c("SNP", "RSID")
  for (i in seq_along(reordered_files)) {
    read_tsv(reordered_files[i], col_types = vroom::cols(.default = "c"), altrep = FALSE) |>
      dplyr::select(dplyr::all_of(first_columns[i]), P, dplyr::everything()) |>
      vroom::vroom_write(reordered_files[i])
  }
  cut_file_size <- file.size(cut_file)
  writeBin(readBin(cut_file, "raw", n = floor(cut_file_size * 0.9)), cut_file)

  # one study is also taken out of the coloc group, so that SNP is no longer its own
  other_study <- "ebi-a-GCST90028992"
  scenario_dir <- prepare_results("reordered_and_cut_files", list(
    coloc_clustered_results = \(results) dplyr::filter(results, !startsWith(unique_study_id, other_study))
  ))
  result <- run_create_db(scenario_dir)
  expect_step_succeeded(result, file.path(scenario_dir, "create_dbs_done"))
  could_not_stream <- grep("Could not stream", result$output, value = TRUE)
  expect_equal(length(could_not_stream), 1)
  expect_match(could_not_stream, "EUR/1/1730405-3355587", fixed = TRUE)
  associations <- read_associations(scenario_dir)
  expect_equal(associations$general, baseline$general)
  still_specific <- dplyr::filter(baseline$specific, !(study_name == other_study & snp %in% clustered$snp))
  expect_equal(nrow(still_specific), nrow(baseline$specific) - 1)
  expect_equal(associations$specific, still_specific)
})

test_that("create_db: general associations are split into tables of whole variants, and staging is removed", {
  full_db <- db_path(baseline_dir, "associations_full")
  metadata <- db_query(full_db, "SELECT * FROM associations_metadata ORDER BY start_variant_id")
  tables <- db_query(full_db, "SELECT table_name FROM information_schema.tables")$table_name
  expect_true(all(metadata$associations_table_name %in% tables))
  expect_false(any(c("associations_staging", "associations") %in% tables))
  expect_false(file.exists(paste0(full_db, ".staging")))

  # variant ranges don't overlap, and every row is inside its table's range
  expect_true(all(utils::head(metadata$stop_variant_id, -1) < utils::tail(metadata$start_variant_id, -1)))
  for (i in seq_len(nrow(metadata))) {
    chunk <- db_query(full_db, glue::glue("SELECT variant_id, study_id FROM {metadata$associations_table_name[i]}"))
    expect_gt(nrow(chunk), 0)
    expect_true(all(chunk$variant_id >= metadata$start_variant_id[i] & chunk$variant_id <= metadata$stop_variant_id[i]))
    expect_equal(anyDuplicated(chunk), 0)
  }
})

test_that("create_db: LD correlations are sign-flipped to match flipped variants", {
  ld <- db_query(db_path(baseline_dir, "ld"), "SELECT * FROM ld")
  expect_gt(nrow(ld), 0)
  expect_true(all(abs(ld$r) <= 1))

  variants <- db_query(baseline_studies_db, "SELECT id, snp, flipped FROM variant_annotations")
  ld_blocks <- db_query(baseline_studies_db, "SELECT id, ld_block FROM ld_blocks")
  block <- "EUR/1/1170341-1730405"
  ld <- dplyr::filter(ld, ld_block_id == ld_blocks$id[ld_blocks$ld_block == block])
  ld$lead <- variants$snp[match(ld$lead_variant_id, variants$id)]
  ld$proxy <- variants$snp[match(ld$proxy_variant_id, variants$id)]
  lead_flipped <- variants$flipped[match(ld$lead_variant_id, variants$id)]
  ld$flip <- lead_flipped != variants$flipped[match(ld$proxy_variant_id, variants$id)]

  block_paths <- ld_block_file_paths(block)
  vars <- read_tsv(block_paths$ld_matrix_vars, col_names = "snp", delim = " ")$snp
  ld_matrix <- as.matrix(read_tsv(block_paths$ld_matrix_vcor, col_names = FALSE, altrep = FALSE))
  raw_r <- ld_matrix[cbind(match(ld$lead, vars), match(ld$proxy, vars))]
  expect_equal(ld$r, ifelse(ld$flip, -raw_r, raw_r), tolerance = 1e-6)
})

test_that("create_db: opengwas source urls point at the dataset page", {
  source_urls <- db_query(baseline_studies_db, paste(
    "SELECT DISTINCT studies.study_name, coloc_groups_wide.source_url FROM coloc_groups_wide",
    "JOIN studies ON coloc_groups_wide.study_id = studies.id"
  ))
  expect_equal(
    source_urls$source_url[source_urls$study_name == "ebi-a-GCST90028992"],
    "https://opengwas.io/datasets/ebi-a-GCST90028992"
  )
})

test_that("create_db: pleiotropy scores are split by genome wide significance and cis/trans", {
  gene_pleiotropy_query <- paste(
    "SELECT gene_annotations.gene, gene_pleiotropy.* FROM gene_pleiotropy",
    "JOIN gene_annotations ON gene_pleiotropy.gene_id = gene_annotations.id ORDER BY gene_annotations.gene"
  )
  variant_pleiotropy_query <- paste(
    "SELECT variant_pleiotropy.* FROM variant_pleiotropy",
    "JOIN variant_annotations ON variant_pleiotropy.variant_id = variant_annotations.id",
    "WHERE variant_annotations.snp = '1:1237752_C_T'"
  )

  # The one coloc group holds a cis eQTL (TNFRSF4), a cis sQTL (TNFRSF18) and a phenotype, all genome wide significant
  baseline_genes <- db_query(baseline_studies_db, gene_pleiotropy_query)
  expect_equal(baseline_genes$gene, c("TNFRSF18", "TNFRSF4"))
  expect_equal(baseline_genes$distinct_protein_coding_genes_cis_gws, c(1, 1))
  expect_equal(baseline_genes$distinct_protein_coding_genes_cis_trans_all, c(1, 1))
  expect_equal(baseline_genes$distinct_trait_categories_cis_gws, baseline_genes$distinct_trait_categories_cis_trans_all)
  baseline_variant <- db_query(baseline_studies_db, variant_pleiotropy_query)
  expect_equal(baseline_variant$distinct_protein_coding_genes_cis_gws, 2)
  expect_equal(baseline_variant$distinct_protein_coding_genes_cis_trans_all, 2)

  sqtl_study <- "qtl-GTEx-sQTL-v10-Brain-Cortex-chr1:1204236:1205370:clu-63--:ENSG00000186891-14"
  scenario_dir <- prepare_results("pleiotropy", edits = list(
    study_extractions = function(results) {
      is_sqtl <- results$study == sqtl_study
      results$cis_trans[is_sqtl] <- "trans"
      results$min_p[is_sqtl] <- "1e-6"
      return(results)
    }
  ))
  result <- run_create_db(scenario_dir)
  expect_step_succeeded(result, file.path(scenario_dir, "create_dbs_done"))
  studies_db_file <- db_path(scenario_dir, "studies")

  genes <- db_query(studies_db_file, gene_pleiotropy_query)
  # TNFRSF18 now only has a trans QTL that is not genome wide significant
  tnfrsf18 <- genes[genes$gene == "TNFRSF18", ]
  expect_equal(tnfrsf18$distinct_trait_categories_cis_all, 0)
  expect_equal(tnfrsf18$distinct_protein_coding_genes_cis_all, 0)
  expect_equal(tnfrsf18$distinct_protein_coding_genes_cis_trans_all, 1)
  expect_equal(tnfrsf18$distinct_trait_categories_cis_trans_gws, 0)
  expect_equal(tnfrsf18$distinct_protein_coding_genes_cis_trans_gws, 0)

  # TNFRSF4 is still cis, but the trans sQTL only counts in its cis_trans_all score
  tnfrsf4 <- genes[genes$gene == "TNFRSF4", ]
  expect_equal(tnfrsf4$distinct_protein_coding_genes_cis_all, 0)
  expect_equal(tnfrsf4$distinct_protein_coding_genes_cis_trans_gws, 0)
  expect_equal(tnfrsf4$distinct_protein_coding_genes_cis_trans_all, 1)
  expect_equal(
    tnfrsf4$distinct_trait_categories_cis_trans_all,
    baseline_genes$distinct_trait_categories_cis_trans_all[baseline_genes$gene == "TNFRSF4"]
  )

  variant <- db_query(studies_db_file, variant_pleiotropy_query)
  expect_equal(variant$distinct_protein_coding_genes_cis_gws, 1)
  expect_equal(variant$distinct_protein_coding_genes_cis_all, 1)
  expect_equal(variant$distinct_protein_coding_genes_cis_trans_gws, 1)
  expect_equal(variant$distinct_protein_coding_genes_cis_trans_all, 2)
})

test_that("create_db: pleiotropy scores follow coloc groups whose variants are merged for being in high LD", {
  lead_snp <- "1:1237752_C_T"
  block <- "EUR/1/1170341-1730405"
  block_paths <- ld_block_file_paths(block)
  vars <- read_tsv(block_paths$ld_matrix_vars, col_names = "snp", delim = " ")$snp
  ld_matrix <- as.matrix(read_tsv(block_paths$ld_matrix_vcor, col_names = FALSE, altrep = FALSE))
  baseline_snps <- db_query(baseline_studies_db, "SELECT snp FROM variant_annotations")$snp
  lead_r <- ld_matrix[match(lead_snp, vars), ]
  partners <- setdiff(vars[abs(lead_r) >= 0.996], lead_snp)
  partners <- intersect(partners, baseline_snps)
  skip_if(length(partners) == 0, "no variant in the fixture block is in r2 >= 0.99 LD with the coloc group variant")

  # a second coloc group, with the same studies, at a variant in high LD with the first group's variant
  scenario_dir <- prepare_results("pleiotropy_merged_variants", edits = list(
    coloc_clustered_results = function(results) {
      second_group <- results
      second_group$coloc_group_id <- as.character(max(as.integer(results$coloc_group_id)) + 1)
      second_group$snp <- partners[1]
      return(dplyr::bind_rows(results, second_group))
    }
  ))
  result <- run_create_db(scenario_dir)
  expect_step_succeeded(result, file.path(scenario_dir, "create_dbs_done"))
  studies_db_file <- db_path(scenario_dir, "studies")

  # both groups now sit on the one representative variant
  coloc_groups <- db_query(studies_db_file, "SELECT * FROM coloc_groups")
  expect_equal(length(unique(coloc_groups$coloc_group_id)), 2)
  expect_equal(length(unique(coloc_groups$variant_id)), 1)

  # pleiotropy is scored on the merged variant only, with no rows left behind for the variants merged into it
  variant_pleiotropy <- db_query(studies_db_file, "SELECT * FROM variant_pleiotropy")
  expect_equal(variant_pleiotropy$variant_id, unique(coloc_groups$variant_id))
  expect_equal(variant_pleiotropy$distinct_protein_coding_genes_cis_trans_all, 2)
})

test_that("create_db: without KEGG or STRING files the pathway tables are empty", {
  expect_equal(db_query(baseline_studies_db, "SELECT count(*) AS n FROM pathway_mappings")$n, 0)
  expect_equal(db_query(baseline_studies_db, "SELECT count(*) AS n FROM pathway_sizes")$n, 0)
})

test_that("create_db: without a trait deduplication file the trait duplicate tables are empty", {
  expect_equal(db_query(baseline_studies_db, "SELECT count(*) AS n FROM trait_duplicates")$n, 0)
  expect_equal(db_query(baseline_studies_db, "SELECT count(*) AS n FROM trait_proxy_groups")$n, 0)
})

test_that("create_db: trait duplicates link to proxy groups, which keep their ids from the latest studies DB", {
  dir.create(trait_cleaning_dir, recursive = TRUE, showWarnings = FALSE)
  withr::defer(unlink(trait_deduplication_file))
  # test-height and not-in-db have no traits in the DB, so the Height proxy group is left out
  vroom::vroom_write(tibble::tribble(
    ~trait, ~duplicate_group, ~is_representative, ~match_rules, ~proxy_group_name, ~proxy_rules,
    "ebi-a-GCST90028992", 1, TRUE, "", "", "",
    "ukb-wes-bm-00000297", 2, TRUE, "", "Heart disease", "icd10",
    "ukb-wes-bm-00000040", 3, TRUE, "", "Back pain", "icd10",
    "not-in-db", 2, FALSE, "ukb_field", "Heart disease", "icd10",
    "test-height", 4, TRUE, "", "Height", ""
  ), trait_deduplication_file, na = "")

  # a latest studies DB holding only an older trait_proxy_groups table
  dir.create(latest_results_dir, recursive = TRUE, showWarnings = FALSE)
  unlink(latest_studies_db)
  withr::defer(unlink(latest_studies_db))
  conn <- duckdb::dbConnect(duckdb::duckdb(), latest_studies_db)
  DBI::dbWriteTable(conn, "trait_proxy_groups", data.frame(id = 7L, name = "Heart disease"))
  DBI::dbDisconnect(conn, shutdown = TRUE)

  scenario_dir <- prepare_results("trait_duplicates")
  result <- run_create_db(scenario_dir)
  expect_step_succeeded(result, file.path(scenario_dir, "create_dbs_done"))
  studies_db_file <- db_path(scenario_dir, "studies")

  proxy_groups <- db_query(studies_db_file, "SELECT * FROM trait_proxy_groups ORDER BY id")
  expect_equal(proxy_groups$name, c("Heart disease", "Back pain"))
  expect_equal(proxy_groups$id, c(7, 8))

  trait_duplicates <- db_query(studies_db_file, paste(
    "SELECT traits.pipeline_id, trait_duplicates.*, trait_proxy_groups.name AS proxy_group_name",
    "FROM trait_duplicates JOIN traits ON trait_duplicates.trait_id = traits.id",
    "LEFT JOIN trait_proxy_groups ON trait_duplicates.proxy_group_id = trait_proxy_groups.id",
    "ORDER BY traits.pipeline_id"
  ))
  expect_equal(trait_duplicates$pipeline_id, c("ebi-a-GCST90028992", "ukb-wes-bm-00000040", "ukb-wes-bm-00000297"))
  expect_equal(trait_duplicates$proxy_group_name, c(NA, "Back pain", "Heart disease"))
  expect_true(all(trait_duplicates$is_representative))
  # empty strings in the file are stored as NULL
  expect_true(all(is.na(trait_duplicates$match_rules)))
  expect_true(is.na(trait_duplicates$proxy_rules[1]))
})

test_that("create_db: ids are kept from the latest studies DB, and new rows get the next id", {
  expect_step_succeeded(baseline_result)
  # a latest studies DB with only the persisted id columns, where studies and study_extractions have different ids
  # to the ones the baseline run gave them, and one study is missing
  dir.create(latest_results_dir, recursive = TRUE, showWarnings = FALSE)
  unlink(latest_studies_db)
  withr::defer(unlink(latest_studies_db))
  conn <- duckdb::dbConnect(duckdb::duckdb(), latest_studies_db)
  for (table in studies_db) {
    if (is.na(table$persist_id_from)) next
    ids <- db_query(baseline_studies_db, glue::glue("SELECT id, {table$persist_id_from} FROM {table$name}"))
    if (table$name %in% c("studies", "study_extractions")) ids$id <- ids$id + 100
    if (table$name == "studies") ids <- dplyr::filter(ids, study_name != "ukb-wes-bm-00000297")
    DBI::dbWriteTable(conn, table$name, ids)
  }
  DBI::dbDisconnect(conn, shutdown = TRUE)

  latest_studies <- db_query(latest_studies_db, "SELECT id, study_name FROM studies")
  latest_extractions <- db_query(latest_studies_db, "SELECT id, unique_study_id FROM study_extractions")

  persisted_dir <- prepare_results("persisted_ids")
  result <- run_create_db(persisted_dir)
  expect_step_succeeded(result, file.path(persisted_dir, "create_dbs_done"))

  studies <- db_query(db_path(persisted_dir, "studies"), "SELECT id, study_name FROM studies")
  kept <- dplyr::inner_join(studies, latest_studies, by = "study_name", suffix = c("", "_latest"))
  expect_equal(nrow(kept), 4)
  expect_equal(kept$id, kept$id_latest)
  expect_equal(studies$id[studies$study_name == "ukb-wes-bm-00000297"], max(latest_studies$id) + 1)

  extractions <- db_query(db_path(persisted_dir, "studies"), "SELECT id, unique_study_id FROM study_extractions")
  kept_extractions <- dplyr::inner_join(
    extractions, latest_extractions,
    by = "unique_study_id", suffix = c("", "_latest")
  )
  expect_equal(nrow(kept_extractions), 6)
  expect_equal(kept_extractions$id, kept_extractions$id_latest)
})

test_that("create_db: rows that cannot be linked are dropped and logged", {
  unknown_extraction <- "unknown-study_EUR/1/1170341-1730405_1"
  edits <- list(
    study_extractions = function(results) {
      missing_snp <- results$study == "ebi-a-GCST90028992" & results$ld_block == "EUR/1/1730405-3355587"
      results$snp[missing_snp] <- "1:2539237_A_T"
      ignored <- results[missing_snp, ] |>
        dplyr::mutate(unique_study_id = sub("_1$", "_2", unique_study_id), snp = "1:2539236_C_T", ignore = "TRUE")
      return(dplyr::bind_rows(results, ignored))
    },
    coloc_clustered_results = function(results) {
      return(dplyr::bind_rows(results, dplyr::mutate(results[1, ], unique_study_id = unknown_extraction)))
    },
    coloc_pairwise_results = function(results) {
      return(dplyr::bind_rows(results, dplyr::mutate(results[1, ], unique_study_b = unknown_extraction)))
    },
    rare_results = function(results) {
      return(dplyr::bind_rows(results, dplyr::mutate(results[1, ], traits = "unknown-rare_EUR_1_2591624-C-T")))
    }
  )
  scenario_dir <- prepare_results("unlinked_rows", edits)
  result <- run_create_db(scenario_dir)
  expect_step_succeeded(result, file.path(scenario_dir, "create_dbs_done"))
  studies_db_file <- db_path(scenario_dir, "studies")

  study_extractions <- db_query(studies_db_file, "SELECT unique_study_id FROM study_extractions")$unique_study_id
  expect_equal(length(study_extractions), 5)
  expect_false("ebi-a-GCST90028992_EUR/1/1730405-3355587_1" %in% study_extractions)
  expect_false("ebi-a-GCST90028992_EUR/1/1730405-3355587_2" %in% study_extractions)
  expect_true(file.exists(file.path(scenario_dir, "missing_snps_in_study_extractions.tsv")))

  expect_equal(db_query(studies_db_file, "SELECT count(*) AS n FROM coloc_groups")$n, 3)
  expect_true(file.exists(file.path(scenario_dir, "missing_stuff_in_clustered_colocs.tsv")))

  coloc_pairs_full <- db_query(db_path(scenario_dir, "coloc_pairs_full"), "SELECT * FROM coloc_pairs")
  expect_equal(nrow(coloc_pairs_full), 3)
  expect_true(file.exists(file.path(scenario_dir, "missing_study_extractions_in_pairwise_colocs.tsv")))

  expect_equal(db_query(studies_db_file, "SELECT count(*) AS n FROM rare_results")$n, 2)
  expect_true(file.exists(file.path(scenario_dir, "missing_study_extractions_in_rare_results.tsv")))
})

test_that("create_db: a rare study is kept under its owner's trait, even when the owner has no extractions", {
  # ukb-wes-bm-00000040 becomes test-height-rare, the rare half of test-height (which has no extractions)
  rename_rare_study <- function(ids) {
    return(sub("^ukb-wes-bm-00000040", "test-height-rare", ids))
  }
  edits <- list(
    studies_processed = function(results) {
      rare <- results$study_name == "ukb-wes-bm-00000040"
      results$study_name[rare] <- "test-height-rare"
      results$trait[rare] <- "test-height"
      results$variant_type[rare] <- variant_types$rare_wgs
      return(results)
    },
    study_extractions = function(results) {
      results$study <- rename_rare_study(results$study)
      results$unique_study_id <- rename_rare_study(results$unique_study_id)
      return(results)
    },
    rare_results = function(results) {
      results$traits <- gsub("ukb-wes-bm-00000040", "test-height-rare", results$traits)
      return(results)
    }
  )
  scenario_dir <- prepare_results("rare_half", edits)
  result <- run_create_db(scenario_dir)
  expect_step_succeeded(result, file.path(scenario_dir, "create_dbs_done"))
  studies_db_file <- db_path(scenario_dir, "studies")

  studies <- db_query(studies_db_file, "SELECT studies.study_name, traits.pipeline_id FROM studies
    JOIN traits ON studies.trait_id = traits.id")
  expect_equal(studies$pipeline_id[studies$study_name == "test-height-rare"], "test-height")
  expect_false("test-height" %in% studies$study_name)

  # no orphan traits: the renamed study's old trait has no study left, so it is dropped
  traits <- db_query(studies_db_file, "SELECT * FROM traits")
  expect_false("ukb-wes-bm-00000040" %in% traits$pipeline_id)
  expect_setequal(traits$pipeline_id, unique(studies$pipeline_id))
  expect_equal(db_query(studies_db_file, "SELECT count(*) AS n FROM rare_results")$n, 2)
})

test_that("create_db: genes are resolved by ensg first, then by name or unambiguous alias", {
  tnfrsf4 <- "ENSG00000186827"
  tnfrsf18 <- "ENSG00000186891"
  edits <- list(studies_processed = function(results) {
    eqtl <- results$study_name == "qtl-GTEx-eQTL-v10-Brain-Cortex-ENSG00000186827-11"
    sqtl <- grepl("GTEx-sQTL", results$study_name)
    phenotype <- results$study_name == "ebi-a-GCST90028992"
    methylation <- results$study_name == "ukb-wes-bm-00000040"
    # ensg wins over a gene name pointing at a different gene
    results$gene[eqtl] <- "TNFRSF18"
    # no ensg: resolved through the HGNC alias GITR
    results$ensg[sqtl] <- NA
    results$gene[sqtl] <- "GITR"
    # FLIP is an alias of 2 genes, so it is left unresolved
    results$gene[phenotype] <- "FLIP"
    # methylation studies never get a gene
    results$data_type[methylation] <- data_types$methylation
    results$gene[methylation] <- "TNFRSF4"
    results$ensg[methylation] <- tnfrsf4
    return(results)
  })
  scenario_dir <- prepare_results("genes", edits)
  result <- run_create_db(scenario_dir)
  expect_step_succeeded(result, file.path(scenario_dir, "create_dbs_done"))

  studies <- db_query(db_path(scenario_dir, "studies"), paste(
    "SELECT studies.study_name, studies.gene, gene_annotations.ensembl_id FROM studies",
    "LEFT JOIN gene_annotations ON studies.gene_id = gene_annotations.id"
  ))
  gene_of <- function(pattern) studies$ensembl_id[grepl(pattern, studies$study_name)]
  expect_equal(gene_of("GTEx-eQTL"), tnfrsf4)
  expect_equal(gene_of("GTEx-sQTL"), tnfrsf18)
  expect_true(is.na(gene_of("ebi-a-GCST90028992")))
  expect_true(is.na(gene_of("ukb-wes-bm-00000040")))
  expect_true(is.na(studies$gene[studies$study_name == "ukb-wes-bm-00000040"]))
})

test_that("create_db: duplicate studies or study extractions fail the step", {
  duplicate_extraction_dir <- prepare_results("duplicate_extractions", list(
    study_extractions = function(results) dplyr::bind_rows(results, results[1, ])
  ))
  result <- run_create_db(duplicate_extraction_dir)
  expect_step_failed(result, file.path(duplicate_extraction_dir, "create_dbs_done"), "duplicate unique_study_id")
  expect_true(file.exists(file.path(duplicate_extraction_dir, "duplicate_study_extractions.tsv")))

  duplicate_study_dir <- prepare_results("duplicate_studies", list(
    studies_processed = function(results) dplyr::bind_rows(results, results[1, ])
  ))
  result <- run_create_db(duplicate_study_dir)
  expect_step_failed(result, file.path(duplicate_study_dir, "create_dbs_done"), "duplicate study_name")
  expect_true(file.exists(file.path(duplicate_study_dir, "duplicate_studies.tsv")))
})

test_that("create_db: --studies_db_only rebuilds only the studies DB, reusing the existing LD DB", {
  scenario_dir <- prepare_results("studies_db_only")
  result <- run_create_db(scenario_dir)
  expect_step_succeeded(result, file.path(scenario_dir, "create_dbs_done"))
  unlink(file.path(scenario_dir, "create_dbs_done"))

  other_dbs <- vapply(setdiff(db_names, "studies"), function(name) db_path(scenario_dir, name), character(1))
  other_db_md5s <- tools::md5sum(other_dbs)

  # a renamed trait shows the studies DB was rebuilt from the new results
  traits_file <- file.path(scenario_dir, "traits_processed.tsv.gz")
  traits <- read_tsv(traits_file, col_types = vroom::cols(.default = "c"))
  traits$trait[traits$study_name == "ebi-a-GCST90028992"] <- "Eosinophil count (renamed)"
  vroom::vroom_write(traits, traits_file, na = "NA")

  result <- run_create_db(scenario_dir, "--studies_db_only")
  expect_step_succeeded(result)
  # the other DBs were not rebuilt, so the step is not marked complete
  expect_false(file.exists(file.path(scenario_dir, "create_dbs_done")))
  expect_equal(tools::md5sum(other_dbs), other_db_md5s)

  studies_db_file <- db_path(scenario_dir, "studies")
  trait_names <- db_query(studies_db_file, "SELECT DISTINCT trait_name FROM coloc_groups_wide")$trait_name
  expect_true("Eosinophil count (renamed)" %in% trait_names)
  coloc_groups <- db_query(studies_db_file, "SELECT * FROM coloc_groups")
  expect_equal(nrow(coloc_groups), 3)
  variant_ids <- db_query(studies_db_file, "SELECT id FROM variant_annotations")$id
  expect_true(all(coloc_groups$variant_id %in% variant_ids))
})

test_that("create_db: --studies_db_only fails without an existing LD DB, leaving the studies DB in place", {
  scenario_dir <- prepare_results("studies_db_only_no_ld")
  studies_db_file <- db_path(scenario_dir, "studies")
  writeLines("existing studies db", studies_db_file)

  result <- run_step(
    "create_db_from_results.R",
    "--results_dir", scenario_dir,
    "--studies_db_file", studies_db_file,
    "--ld_db_file", file.path(scenario_dir, "missing_ld.db"),
    "--studies_db_only"
  )
  expect_step_failed(result, error_pattern = "needs an existing LD DB")
  expect_equal(readLines(studies_db_file), "existing studies db")
})
