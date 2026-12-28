source("../pipeline_steps/constants.R")
source("../pipeline_steps/database_definitions.R")

library(dplyr)
library(duckdb)
library(data.table)
library(validate)
library(tidyr)
library(R.utils)
library(purrr)
library(furrr)
library(parallel)

# NOTE: currently run with Rscript create_test_db_from_results.R --study_ids 5020 54929 \
#   -results_dir /local-scratch/projects/genotype-phenotype-map/results/1.0.0

parser <- argparser::arg_parser("Create test DuckDB from pipeline results")
parser <- argparser::add_argument(parser,
  "--study_ids",
  help = "Space separated list of study ids",
  type = "character",
  nargs = Inf
)
parser <- argparser::add_argument(
  parser,
  "--results_dir",
  help = "Results directory to be used (default: current results directory)",
  type = "character"
)
args <- argparser::parse_args(parser)

dummy_upload_guid <- "00000000-0000-4000-8000-000000000001"

main <- function() {
  study_ids <- split_string_into_vector(args$study_ids)

  orig_studies_db_file <- file.path(args$results_dir, "studies.db")
  orig_ld_db_file <- file.path(args$results_dir, "ld.db")
  orig_associations_db_file <- file.path(args$results_dir, "associations.db")
  orig_associations_full_db_file <- file.path(args$results_dir, "associations_full.db")
  orig_coloc_pairs_db_file <- file.path(args$results_dir, "coloc_pairs.db")

  studies_db_file <- file.path(args$results_dir, "studies_small.db")
  ld_db_file <- file.path(args$results_dir, "ld_small.db")
  associations_db_file <- file.path(args$results_dir, "associations_small.db")
  associations_full_db_file <- file.path(args$results_dir, "associations_full_small.db")
  coloc_pairs_db_file <- file.path(args$results_dir, "coloc_pairs_small.db")
  gwas_upload_db_file <- file.path(args$results_dir, "gwas_upload_small.db")

  unlink(studies_db_file)
  unlink(ld_db_file)
  unlink(associations_db_file)
  unlink(associations_full_db_file)
  unlink(coloc_pairs_db_file)
  unlink(gwas_upload_db_file)

  orig_studies_con <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), orig_studies_db_file, read_only = TRUE)
  orig_ld_con <- duckdb::dbConnect(
    duckdb::duckdb(shared_home = TRUE), orig_ld_db_file, read_only = TRUE
  )
  orig_associations_con <- duckdb::dbConnect(
    duckdb::duckdb(shared_home = TRUE), orig_associations_db_file, read_only = TRUE
  )
  orig_associations_full_con <- duckdb::dbConnect(
    duckdb::duckdb(shared_home = TRUE), orig_associations_full_db_file, read_only = TRUE
  )
  orig_coloc_pairs_con <- duckdb::dbConnect(
    duckdb::duckdb(shared_home = TRUE), orig_coloc_pairs_db_file, read_only = TRUE
  )

  studies_con <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), studies_db_file)
  ld_con <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), ld_db_file)
  associations_con <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), associations_db_file)
  associations_full_con <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), associations_full_db_file)
  coloc_pairs_con <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), coloc_pairs_db_file)
  gwas_upload_con <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), gwas_upload_db_file)

  # remove text of foreign key constraints from all tables
  lapply(studies_db, \(table) {
    query <- sub(",\n.\\s+FOREIGN.*", ")", table$query)
    DBI::dbExecute(studies_con, query)
    return()
  })
  safe_lapply(additional_studies_tables, function(table) {
    DBI::dbExecute(studies_con, table$query)
    # DBI::dbExecute(studies_con, table$indexes)
    return()
  })

  DBI::dbExecute(ld_con, ld_table$query)
  DBI::dbExecute(coloc_pairs_con, coloc_pairs_significant_table$query)
  lapply(gwas_upload_db, \(table) DBI::dbExecute(gwas_upload_con, table$query))

  study_sources <- DBI::dbGetQuery(orig_studies_con, "SELECT * FROM study_sources")
  DBI::dbAppendTable(studies_con, "study_sources", study_sources)

  ld_blocks <- DBI::dbGetQuery(orig_studies_con, "SELECT * FROM ld_blocks")
  DBI::dbAppendTable(studies_con, "ld_blocks", ld_blocks)

  coloc_groups <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf(
      "SELECT coloc_group_id FROM coloc_groups WHERE study_id IN (%s)",
      paste(study_ids, collapse = ",")
    )
  )
  coloc_groups <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf(
      "SELECT * FROM coloc_groups WHERE coloc_group_id IN (%s)",
      paste(coloc_groups$coloc_group_id, collapse = ",")
    )
  )

  coloc_groups_wide <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf(
      "SELECT * FROM coloc_groups_wide WHERE coloc_group_id IN (%s)",
      paste(coloc_groups$coloc_group_id, collapse = ",")
    )
  )

  study_ids <- unique(c(coloc_groups$study_id, study_ids))
  DBI::dbAppendTable(studies_con, "coloc_groups", coloc_groups)
  DBI::dbAppendTable(studies_con, "coloc_groups_wide", coloc_groups_wide)

  rare_results_groups <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf(
      "SELECT rare_result_group_id FROM rare_results WHERE study_id IN (%s)",
      paste(study_ids, collapse = ",")
    )
  )
  rare_results_groups <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf(
      "SELECT * FROM rare_results WHERE rare_result_group_id IN (%s)",
      paste(rare_results_groups$rare_result_group_id, collapse = ",")
    )
  )
  DBI::dbAppendTable(studies_con, "rare_results", rare_results_groups)

  study_ids <- unique(c(study_ids, rare_results_groups$study_id))

  studies <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf("SELECT * FROM studies WHERE id IN (%s)", paste(study_ids, collapse = ","))
  )
  DBI::dbAppendTable(studies_con, "studies", studies)

  traits <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf("SELECT * FROM traits WHERE id IN (%s)", paste(studies$trait_id, collapse = ","))
  )
  DBI::dbAppendTable(studies_con, "traits", traits)

  trait_proxy_groups <- DBI::dbGetQuery(orig_studies_con, "SELECT * FROM trait_proxy_groups")
  DBI::dbAppendTable(studies_con, "trait_proxy_groups", trait_proxy_groups)

  trait_duplicates <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf("SELECT * FROM trait_duplicates WHERE trait_id IN (%s)", paste(traits$id, collapse = ","))
  )
  DBI::dbAppendTable(studies_con, "trait_duplicates", trait_duplicates)

  study_extraction_ids <- unique(c(coloc_groups$study_extraction_id, rare_results_groups$study_extraction_id))
  study_extractions <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf(
      "SELECT * FROM study_extractions WHERE id IN (%s)",
      paste(study_extraction_ids, collapse = ",")
    )
  )
  study_extractions_wide <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf(
      "SELECT * FROM study_extractions_wide WHERE id IN (%s)",
      paste(study_extraction_ids, collapse = ",")
    )
  )
  DBI::dbAppendTable(studies_con, "study_extractions", study_extractions)
  DBI::dbAppendTable(studies_con, "study_extractions_wide", study_extractions_wide)

  rare_results <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf(
      "SELECT * FROM rare_results_wide WHERE rare_result_group_id IN (%s)",
      paste(rare_results_groups$rare_result_group_id, collapse = ",")
    )
  )
  DBI::dbAppendTable(studies_con, "rare_results_wide", rare_results)

  variant_ids_to_keep <- unique(c(study_extractions$variant_id, coloc_groups$variant_id, rare_results$variant_id))

  variant_annotations <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf(
      "SELECT * FROM variant_annotations WHERE id IN (%s)",
      paste(variant_ids_to_keep, collapse = ",")
    )
  )
  DBI::dbAppendTable(studies_con, "variant_annotations", variant_annotations)

  genes_to_keep <- unique(na.omit(c(study_extractions$gene_id, rare_results$gene_id, studies$gene_id)))

  gene_annotations <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf(
      "SELECT * FROM gene_annotations WHERE id IN (%s)",
      paste(genes_to_keep, collapse = ",")
    )
  )
  DBI::dbAppendTable(studies_con, "gene_annotations", gene_annotations)

  variant_pleiotropy <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf(
      "SELECT * FROM variant_pleiotropy WHERE variant_id IN (%s)",
      paste(variant_ids_to_keep, collapse = ",")
    )
  )
  DBI::dbAppendTable(studies_con, "variant_pleiotropy", variant_pleiotropy)

  gene_pleiotropy <- DBI::dbGetQuery(
    orig_studies_con,
    sprintf(
      "SELECT * FROM gene_pleiotropy WHERE gene_id IN (%s)",
      paste(genes_to_keep, collapse = ",")
    )
  )
  DBI::dbAppendTable(studies_con, "gene_pleiotropy", gene_pleiotropy)

  tryCatch({
    pathway_mappings <- DBI::dbGetQuery(
      orig_studies_con,
      sprintf(
        "SELECT * FROM pathway_mappings WHERE gene_id IN (%s)",
        paste(genes_to_keep, collapse = ",")
      )
    )
    DBI::dbAppendTable(studies_con, "pathway_mappings", pathway_mappings)

    if (nrow(pathway_mappings) > 0) {
      pathway_sizes <- DBI::dbGetQuery(
        orig_studies_con,
        sprintf(
          "SELECT * FROM pathway_sizes WHERE term_id IN (%s)",
          paste(sprintf("'%s'", unique(pathway_mappings$term_id)), collapse = ",")
        )
      )
      DBI::dbAppendTable(studies_con, "pathway_sizes", pathway_sizes)
    }
    message("Copied ", nrow(pathway_mappings), " pathway mappings to test DB")
  }, error = function(e) {
    message("Pathway tables not found in source DB, skipping: ", conditionMessage(e))
    return(invisible(NULL))
  })

  coloc_pairs <- DBI::dbGetQuery(
    orig_coloc_pairs_con,
    sprintf(
      "SELECT * FROM coloc_pairs WHERE study_extraction_a_id IN (%s) AND study_extraction_b_id IN (%s)",
      paste(coloc_groups$study_extraction_id, collapse = ","),
      paste(coloc_groups$study_extraction_id, collapse = ",")
    )
  )
  DBI::dbAppendTable(coloc_pairs_con, "coloc_pairs", coloc_pairs)


  create_associations_table_query <- sub("table_name", "associations", associations_db$associations$query)
  DBI::dbExecute(associations_con, create_associations_table_query)
  associations <- DBI::dbGetQuery(
    orig_associations_con,
    sprintf(
      "SELECT * FROM associations WHERE variant_id IN (%s) AND study_id IN (%s)",
      paste(variant_ids_to_keep, collapse = ","),
      paste(studies$id, collapse = ",")
    )
  )
  DBI::dbAppendTable(associations_con, "associations", associations)

  DBI::dbExecute(associations_full_con, associations_db$associations_metadata$query)
  associations_metadata <- DBI::dbGetQuery(orig_associations_full_con, "SELECT * FROM associations_metadata")
  all_associations <- lapply(associations_metadata$associations_table_name, function(table_name) {
    create_table_query <- sub("table_name", table_name, associations_db$associations$query)
    DBI::dbExecute(associations_full_con, create_table_query)
    associations <- DBI::dbGetQuery(
      orig_associations_full_con,
      sprintf(
        "SELECT * FROM %s WHERE variant_id IN (%s) AND study_id IN (%s)",
        table_name,
        paste(variant_ids_to_keep, collapse = ","),
        paste(studies$id, collapse = ",")
      )
    )
    return(associations)
  })
  all_associations <- do.call(rbind, all_associations)
  DBI::dbAppendTable(associations_full_con, "associations_1", all_associations)
  associations_metadata <- data.frame(
    start_variant_id = 1,
    stop_variant_id = .Machine$integer.max,
    associations_table_name = "associations_1"
  )
  DBI::dbAppendTable(associations_full_con, "associations_metadata", associations_metadata)

  ld_to_keep <- DBI::dbGetQuery(
    orig_ld_con,
    sprintf(
      "SELECT * FROM ld WHERE lead_variant_id IN (%s) OR proxy_variant_id IN (%s)",
      paste(variant_ids_to_keep, collapse = ","),
      paste(variant_ids_to_keep, collapse = ",")
    )
  )
  DBI::dbAppendTable(ld_con, "ld", ld_to_keep)

  # A dummy GWAS upload, stored the way the API stores a completed one. It copies the requested studies, so it is in
  # all of their coloc groups and, through its rare half ({guid}-rare), all of their rare result groups.
  # Ids are left to the tables' sequences, so that uploads added later don't clash with them.
  copied_study_ids <- as.integer(split_string_into_vector(args$study_ids))
  copied_study <- dplyr::filter(studies, id == copied_study_ids[1])
  DBI::dbAppendTable(gwas_upload_con, "gwas_upload", data.frame(
    guid = dummy_upload_guid,
    email = "dummy@example.com",
    name = "Dummy GWAS upload",
    sample_size = copied_study$sample_size,
    ancestry = copied_study$ancestry,
    variable_type = copied_study$variable_type,
    is_published = FALSE,
    should_be_added = FALSE,
    status = "completed",
    created_at = as.POSIXct("2025-01-01", tz = "UTC"),
    updated_at = as.POSIXct("2025-01-01", tz = "UTC")
  ))
  upload_id <- DBI::dbGetQuery(gwas_upload_con, "SELECT id FROM gwas_upload")$id

  # One upload extraction per group, copied from the requested study in that group
  snps <- dplyr::select(variant_annotations, variant_id = id, snp)
  copied_colocs <- coloc_groups_wide |>
    dplyr::filter(study_id %in% copied_study_ids) |>
    dplyr::arrange(coloc_group_id, study_id) |>
    dplyr::distinct(coloc_group_id, .keep_all = TRUE) |>
    dplyr::inner_join(snps, by = "variant_id") |>
    dplyr::group_by(ld_block) |>
    dplyr::mutate(
      study = dummy_upload_guid,
      unique_study_id = paste0(study, "_", ld_block, "_", dplyr::row_number()),
      file = paste0(
        "gwas_upload/", dummy_upload_guid, "/finemapped/",
        gsub("[/-]", "_", ld_block), "_", dplyr::row_number(), ".tsv.gz"
      )
    ) |>
    dplyr::ungroup()
  copied_rare_results <- rare_results |>
    dplyr::filter(study_id %in% copied_study_ids) |>
    dplyr::arrange(rare_result_group_id, study_id) |>
    dplyr::distinct(rare_result_group_id, .keep_all = TRUE) |>
    dplyr::inner_join(snps, by = "variant_id") |>
    dplyr::mutate(
      study = paste0(dummy_upload_guid, "-rare"),
      file_prefix = paste0(sub("/.*", "", ld_block), "_", chr, "_", bp),
      unique_study_id = paste0(study, "_", file_prefix, gsub("_", "-", sub("^[^_]*", "", snp))),
      file = paste0("gwas_upload/", dummy_upload_guid, "/rare/standardised/", file_prefix, ".tsv.gz")
    )

  upload_extractions <- dplyr::bind_rows(copied_colocs, copied_rare_results) |>
    dplyr::mutate(gwas_upload_id = upload_id)
  DBI::dbAppendTable(gwas_upload_con, "study_extractions", dplyr::select(
    upload_extractions,
    gwas_upload_id, variant_id, snp, ld_block_id, unique_study_id, study, file, chr, bp, min_p, ld_block
  ))
  upload_extraction_ids <- DBI::dbGetQuery(
    gwas_upload_con,
    "SELECT id AS upload_study_extraction_id, unique_study_id FROM study_extractions"
  )
  upload_extractions <- dplyr::inner_join(upload_extractions, upload_extraction_ids, by = "unique_study_id")

  upload_coloc_groups <- coloc_groups |>
    dplyr::rename(existing_study_extraction_id = study_extraction_id) |>
    dplyr::bind_rows(dplyr::filter(upload_extractions, !is.na(coloc_group_id))) |>
    dplyr::mutate(gwas_upload_id = upload_id) |>
    dplyr::select(
      gwas_upload_id, coloc_group_id, existing_study_extraction_id, upload_study_extraction_id,
      variant_id, ld_block_id, h4_connectedness, h3_connectedness
    )
  DBI::dbAppendTable(gwas_upload_con, "coloc_groups", upload_coloc_groups)

  existing_rare_results <- rare_results |>
    dplyr::filter(rare_result_group_id %in% copied_rare_results$rare_result_group_id)
  upload_rare_results <- existing_rare_results |>
    dplyr::rename(existing_study_id = study_id, existing_study_extraction_id = study_extraction_id) |>
    dplyr::bind_rows(dplyr::filter(upload_extractions, !is.na(rare_result_group_id))) |>
    dplyr::mutate(gwas_upload_id = upload_id) |>
    dplyr::select(
      gwas_upload_id, rare_result_group_id, existing_study_id, existing_study_extraction_id,
      upload_study_extraction_id, variant_id, ld_block_id, gene_id, min_p
    )
  DBI::dbAppendTable(gwas_upload_con, "rare_results", upload_rare_results)

  # The upload has the coloc pairs of the extractions it copies, plus a pair with each of those extractions
  upload_coloc_pairs <- dplyr::bind_rows(
    dplyr::rename(
      coloc_pairs,
      copied_id = study_extraction_a_id, existing_study_extraction_b_id = study_extraction_b_id
    ),
    dplyr::rename(
      coloc_pairs,
      copied_id = study_extraction_b_id, existing_study_extraction_b_id = study_extraction_a_id
    ),
    dplyr::transmute(
      copied_colocs,
      copied_id = study_extraction_id,
      existing_study_extraction_b_id = study_extraction_id,
      ld_block_id,
      h3 = 0.01,
      h4 = 0.99,
      false_positive = FALSE,
      false_negative = FALSE
    )
  ) |>
    dplyr::inner_join(
      dplyr::select(
        upload_extractions,
        copied_id = study_extraction_id, upload_study_extraction_a_id = upload_study_extraction_id
      ),
      by = "copied_id"
    ) |>
    dplyr::mutate(gwas_upload_id = upload_id, ignore = FALSE) |>
    dplyr::select(
      gwas_upload_id, upload_study_extraction_a_id, existing_study_extraction_b_id, ld_block_id,
      h3, h4, false_positive, false_negative, ignore
    )
  DBI::dbAppendTable(gwas_upload_con, "coloc_pairs", upload_coloc_pairs)

  # study_id is the upload's id for its own associations, the GP map studies have existing_study_id instead
  upload_associations <- dplyr::bind_rows(
    associations |>
      dplyr::semi_join(upload_extractions, by = c("study_id", "variant_id")) |>
      dplyr::distinct(variant_id, .keep_all = TRUE) |>
      dplyr::mutate(study_id = upload_id),
    associations |>
      dplyr::semi_join(dplyr::bind_rows(coloc_groups, existing_rare_results), by = c("study_id", "variant_id")) |>
      dplyr::rename(existing_study_id = study_id)
  ) |>
    dplyr::mutate(gwas_upload_id = upload_id)
  DBI::dbAppendTable(gwas_upload_con, "associations", upload_associations)
  message(
    "Created dummy GWAS upload ", dummy_upload_guid, " in ", nrow(copied_colocs), " coloc groups and ",
    nrow(copied_rare_results), " rare result groups"
  )

  DBI::dbDisconnect(studies_con, shutdown = TRUE)
  DBI::dbDisconnect(ld_con, shutdown = TRUE)
  DBI::dbDisconnect(associations_con, shutdown = TRUE)
  DBI::dbDisconnect(associations_full_con, shutdown = TRUE)
  DBI::dbDisconnect(coloc_pairs_con, shutdown = TRUE)
  DBI::dbDisconnect(gwas_upload_con, shutdown = TRUE)
  return()
}

split_string_into_vector <- function(input_string) {
  return(unlist(strsplit(input_string, "[ ]")))
}

main()
