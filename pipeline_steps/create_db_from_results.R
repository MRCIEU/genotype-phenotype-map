source("constants.R")
source("database_definitions.R")
source("gwas_calculations.R")

parser <- argparser::arg_parser("Create DuckDB from pipeline results")
parser <- argparser::add_argument(
  parser,
  "--results_dir",
  help = "Results directory to read compiled results from (required, e.g. $RESULTS_DIR/<PIPELINE_VERSION>/)",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--studies_db_file",
  help = "Studies DB file",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--associations_full_db_file",
  help = "Associations DB file",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--associations_specific_db_file",
  help = "Associations specific DB file",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--coloc_pairs_full_db_file",
  help = "Coloc pairs DB file",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--coloc_pairs_significant_db_file",
  help = "Coloc pairs DB file",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--ld_db_file",
  help = "LD DB file",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--gwas_upload_db_file",
  help = "GWAS upload DB file",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--completed_output_file",
  help = "Completed output file",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--studies_db_only",
  help = "Only recreate the studies DB, reading the existing LD DB and leaving every other DB untouched",
  flag = TRUE
)
parser <- argparser::add_argument(
  parser,
  "--map_version",
  help = "Map version (run_pipeline.sh -v) to record in the studies DB's gpmap_version table",
  type = "character",
  default = Sys.getenv("PIPELINE_VERSION")
)

args <- argparser::parse_args(parser)

main <- function() {
  if (is.na(args$results_dir) || !dir.exists(args$results_dir)) {
    stop("--results_dir must be an existing results directory: ", args$results_dir)
  }
  if (args$studies_db_only && !file.exists(args$ld_db_file)) {
    stop("--studies_db_only needs an existing LD DB: ", args$ld_db_file)
  }
  if (is.na(args$map_version) || args$map_version == "") {
    stop("--map_version (or the PIPELINE_VERSION environment variable) is required")
  }

  if (file.exists(args$studies_db_file)) file.remove(args$studies_db_file)
  studies_conn <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), args$studies_db_file)
  lapply(studies_db, \(table) {
    DBI::dbExecute(studies_conn, table$query)
    if (!is.null(table$indexes)) DBI::dbExecute(studies_conn, table$indexes)
    return()
  })
  DBI::dbExecute(studies_conn, gpmap_version_table$query)
  DBI::dbAppendTable(
    studies_conn,
    gpmap_version_table$name,
    data.frame(map_version = args$map_version, created_at = Sys.time())
  )

  if (args$studies_db_only) {
    # The existing LD DB is only read, to merge colocalising SNPs in high LD
    ld_conn <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), args$ld_db_file, read_only = TRUE)

    message("Creating studies db only")
    studies_db <- populate_existing_row_ids(studies_db)
    studies_db <- load_data_for_studies_db(studies_db, studies_conn)
    studies_db <- match_causal_snps_in_high_ld(ld_conn, studies_conn, studies_db)
    create_wide_tables(studies_conn)

    DBI::dbDisconnect(studies_conn, shutdown = TRUE)
    DBI::dbDisconnect(ld_conn, shutdown = TRUE)
    return()
  }

  if (file.exists(args$ld_db_file)) file.remove(args$ld_db_file)
  if (file.exists(args$associations_full_db_file)) file.remove(args$associations_full_db_file)
  if (file.exists(args$associations_specific_db_file)) file.remove(args$associations_specific_db_file)
  if (file.exists(args$coloc_pairs_full_db_file)) file.remove(args$coloc_pairs_full_db_file)
  if (file.exists(args$coloc_pairs_significant_db_file)) file.remove(args$coloc_pairs_significant_db_file)
  if (file.exists(args$gwas_upload_db_file)) file.remove(args$gwas_upload_db_file)

  ld_conn <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), args$ld_db_file)
  associations_full_conn <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), args$associations_full_db_file)
  associations_specific_conn <- duckdb::dbConnect(
    duckdb::duckdb(shared_home = TRUE), args$associations_specific_db_file
  )
  coloc_pairs_full_conn <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), args$coloc_pairs_full_db_file)
  coloc_pairs_significant_conn <- duckdb::dbConnect(
    duckdb::duckdb(shared_home = TRUE), args$coloc_pairs_significant_db_file
  )
  gwas_upload_conn <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), args$gwas_upload_db_file)

  lapply(gwas_upload_db, \(table) DBI::dbExecute(gwas_upload_conn, table$query))
  DBI::dbExecute(coloc_pairs_full_conn, coloc_pairs_full_table$query)
  DBI::dbExecute(coloc_pairs_significant_conn, coloc_pairs_significant_table$query)
  DBI::dbExecute(ld_conn, ld_table$query)

  message("Creating studies db")
  studies_db <- populate_existing_row_ids(studies_db)
  studies_db <- load_data_for_studies_db(studies_db, studies_conn)

  all_relevant_snps <- find_relevant_snps(studies_db)

  message("Creating ld db...")
  load_data_into_ld_db(ld_conn, studies_db, all_relevant_snps)
  studies_db <- match_causal_snps_in_high_ld(ld_conn, studies_conn, studies_db)
  create_wide_tables(studies_conn)

  message("Creating associations db...")
  load_data_into_associations_db(
    associations_full_conn,
    associations_specific_conn,
    studies_db,
    all_relevant_snps,
    staging_db_file = paste0(args$associations_full_db_file, ".staging")
  )

  message("Creating coloc pairs db...")
  load_data_into_coloc_pairs_db(coloc_pairs_full_conn, coloc_pairs_significant_conn, studies_db)

  DBI::dbDisconnect(studies_conn, shutdown = TRUE)
  DBI::dbDisconnect(associations_full_conn, shutdown = TRUE)
  DBI::dbDisconnect(associations_specific_conn, shutdown = TRUE)
  DBI::dbDisconnect(coloc_pairs_full_conn, shutdown = TRUE)
  DBI::dbDisconnect(coloc_pairs_significant_conn, shutdown = TRUE)
  DBI::dbDisconnect(ld_conn, shutdown = TRUE)
  DBI::dbDisconnect(gwas_upload_conn, shutdown = TRUE)

  vroom::vroom_write(data.frame(), args$completed_output_file)
  return()
}

populate_existing_row_ids <- function(tables) {
  latest_studies_db_file <- file.path(latest_results_dir, "studies.db")
  if (!file.exists(latest_studies_db_file)) {
    conn <- NULL
  } else {
    conn <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), latest_studies_db_file, read_only = TRUE)
  }

  for (table_name in names(tables)) {
    table <- tables[[table_name]]

    if (!is.na(table$persist_id_from)) {
      # Tables new to this build are not in the latest studies db yet
      if (is.null(conn) || !DBI::dbExistsTable(conn, table_name)) {
        tables[[table_name]]$existing_ids <- tibble::tibble(
          id = integer(0),
          !!rlang::sym(table$persist_id_from) := character(0)
        )
      } else {
        existing_ids <- DBI::dbGetQuery(conn, glue::glue("SELECT id, {table$persist_id_from} FROM {table_name}"))
        tables[[table_name]]$existing_ids <- existing_ids
      }
    }
  }

  if (!is.null(conn)) DBI::dbDisconnect(conn, shutdown = TRUE)
  return(tables)
}

populate_missing_row_ids <- function(table, id_column_name) {
  max_id <- suppressWarnings(max(table[[id_column_name]], na.rm = TRUE))
  if (!is.finite(max_id)) max_id <- 0

  na_idx <- which(is.na(table[[id_column_name]]))
  if (length(na_idx) > 0) {
    table[[id_column_name]][na_idx] <- seq(from = max_id + 1, length.out = length(na_idx))
  }
  return(table)
}

# Adds existing ids to the table if they exist, and assigns new sequential ids to rows where id is NA
resolve_ids_for_table <- function(table, existing_ids = NULL, join_by) {
  if (is.null(existing_ids)) {
    return(table)
  }

  table <- table |> dplyr::left_join(existing_ids, by = join_by)

  max_id <- suppressWarnings(max(table$id, na.rm = TRUE))
  if (!is.finite(max_id)) max_id <- 0

  na_idx <- which(is.na(table$id))
  if (length(na_idx) > 0) {
    table$id[na_idx] <- seq(from = max_id + 1, length.out = length(na_idx))
  }
  table <- table[order(table$id), ]
  return(table)
}

#' Load study_sources rows from summary_stats and ogquery metadata.csv files.
#' Keeps per-file citations out of studies_processed; only used when building the DB.
load_summary_stats_study_sources <- function() {
  study_list_file <- if (!is.na(TEST_RUN)) {
    "../tests/data/study_list.csv"
  } else {
    "data/study_list.csv"
  }
  if (!file.exists(study_list_file)) {
    return(data.frame(source = character(), name = character(), url = character(), doi = character()))
  }

  study_list <- vroom::vroom(study_list_file, show_col_types = F)
  summary_stats_entries <- dplyr::filter(
    study_list,
    data_format %in% c(data_formats$summary_stats, data_formats$ogquery)
  )
  if (nrow(summary_stats_entries) == 0) {
    return(data.frame(source = character(), name = character(), url = character(), doi = character()))
  }

  sources <- apply(summary_stats_entries, 1, function(entry) {
    metadata_file <- file.path(entry[["data_location"]], "metadata.csv")
    if (!file.exists(metadata_file)) {
      return(data.frame(source = character(), name = character(), url = character(), doi = character()))
    }

    metadata <- vroom::vroom(metadata_file, show_col_types = F)
    required_cols <- c("source", "name", "url", "doi")
    if (!all(required_cols %in% colnames(metadata))) {
      return(data.frame(source = character(), name = character(), url = character(), doi = character()))
    }

    return(
      metadata |>
        dplyr::mutate(
          source = gsub("_", "-", source),
          url = ifelse(is.na(url), "", as.character(url)),
          doi = ifelse(is.na(doi), "", as.character(doi))
        ) |>
        dplyr::filter(!is.na(source) & source != "" & !is.na(name) & name != "") |>
        dplyr::distinct(source, .keep_all = TRUE) |>
        dplyr::select(source, name, url, doi)
    )
  }) |>
    dplyr::bind_rows()

  if (nrow(sources) == 0) {
    return(data.frame(source = character(), name = character(), url = character(), doi = character()))
  }
  return(dplyr::distinct(sources, source, .keep_all = TRUE))
}

load_data_for_studies_db <- function(studies_db, studies_conn) {
  static_sources <- vroom::vroom(file.path("data/study_sources.csv"), show_col_types = F)
  # study_list.csv names every metadata.csv, so only add the sources of studies in this release
  released_sources <- vroom::vroom(
    file.path(args$results_dir, "studies_processed.tsv.gz"),
    show_col_types = F,
    col_select = "source"
  )$source
  dynamic_sources <- load_summary_stats_study_sources() |>
    dplyr::filter(source %in% released_sources)
  studies_db$study_sources$data <- dplyr::bind_rows(
    static_sources,
    dplyr::filter(dynamic_sources, !source %in% static_sources$source)
  ) |>
    resolve_ids_for_table(studies_db$study_sources$existing_ids, studies_db$study_sources$persist_id_from) |>
    dplyr::select(get_table_column_names(studies_db$study_sources))

  studies_db$ld_blocks$data <- vroom::vroom(file.path("data/ld_blocks.tsv"), show_col_types = F) |>
    dplyr::mutate(ld_block = paste0(ancestry, "/", chr, "/", start, "-", stop)) |>
    resolve_ids_for_table(studies_db$ld_blocks$existing_ids, studies_db$ld_blocks$persist_id_from) |>
    dplyr::select(get_table_column_names(studies_db$ld_blocks))

  studies_db$gene_annotations$data <- vroom::vroom(
    file.path(variant_annotation_dir, "gene_info.tsv"),
    show_col_types = F
  ) |>
    dplyr::rename(gene_aliases = gene_alias) |>
    resolve_ids_for_table(studies_db$gene_annotations$existing_ids, studies_db$gene_annotations$persist_id_from) |>
    dplyr::select(get_table_column_names(studies_db$gene_annotations))

  studies_db$study_extractions$data <- vroom::vroom(
    file.path(args$results_dir, "study_extractions.tsv.gz"),
    show_col_types = F
  )

  sources_subset <- studies_db$study_sources$data |>
    dplyr::select(source, id) |>
    dplyr::rename(source_id = id)

  gene_subset_ensembl_id <- studies_db$gene_annotations$data |>
    dplyr::select(ensembl_id, id) |>
    dplyr::rename(gene_id_from_ensembl_id = id)

  # Name fallback (used when a study has no ensg) resolves current symbols and
  # HGNC aliases, so old names keep linking after gene-name re-syncs
  gene_subset_gene_name <- studies_db$gene_annotations$data |>
    dplyr::select(id, ensembl_id, gene) |>
    dplyr::left_join(
      vroom::vroom(file.path(variant_annotation_dir, "gene_info.tsv"), show_col_types = F) |>
        dplyr::select(ensembl_id, gene_alias),
      by = "ensembl_id"
    ) |>
    build_gene_name_lookup() |>
    dplyr::rename(gene_id_from_name = gene_id)

  # Remove the studies that don't have any study extractions
  studies_db$studies$data <- vroom::vroom(
    file.path(args$results_dir, "studies_processed.tsv.gz"),
    show_col_types = F,
    col_types = studies_processed_column_types
  ) |>
    dplyr::left_join(sources_subset, by = c("source" = "source")) |>
    dplyr::left_join(gene_subset_ensembl_id, by = c("ensg" = "ensembl_id")) |>
    dplyr::left_join(gene_subset_gene_name, by = c("gene" = "gene_name")) |>
    dplyr::mutate(
      gene_id = dplyr::case_when(
        data_type == data_types$methylation ~ NA_integer_,
        !is.na(gene_id_from_ensembl_id) ~ gene_id_from_ensembl_id,
        is.na(gene_id_from_ensembl_id) & !is.na(gene_id_from_name) ~ gene_id_from_name,
        TRUE ~ NA_integer_
      ),
      gene = dplyr::if_else(data_type == data_types$methylation, NA_character_, gene)
    ) |>
    dplyr::rename(variable_type = category) |>
    dplyr::filter(study_name %in% studies_db$study_extractions$data$study) |>
    resolve_ids_for_table(studies_db$studies$existing_ids, studies_db$studies$persist_id_from)


  # Keep the traits of the kept studies. A trait's owner ({name} for {name}-rare) needs no extractions of its own
  studies_db$traits$data <- vroom::vroom(
    file.path(args$results_dir, "traits_processed.tsv.gz"),
    show_col_types = F
  ) |>
    dplyr::filter(study_name %in% studies_db$studies$data$trait) |>
    dplyr::rename(trait_name = trait, pipeline_id = study_name, trait_category = category) |>
    resolve_ids_for_table(studies_db$traits$existing_ids, studies_db$traits$persist_id_from) |>
    dplyr::select(get_table_column_names(studies_db$traits))

  traits_subset <- studies_db$traits$data |>
    dplyr::select(pipeline_id, id) |>
    dplyr::rename(trait_id = id)

  # Generated by scripts/deduplicate_traits.R; one row per trait with its duplicate group and proxy group
  if (file.exists(trait_deduplication_file)) {
    trait_deduplication <- vroom::vroom(
      trait_deduplication_file,
      col_types = vroom::cols(proxy_group_name = "c", proxy_rules = "c", match_rules = "c"),
      show_col_types = F
    ) |>
      dplyr::inner_join(traits_subset, by = c("trait" = "pipeline_id")) |>
      dplyr::mutate(
        match_rules = dplyr::na_if(match_rules, ""),
        proxy_group_name = dplyr::na_if(proxy_group_name, ""),
        proxy_rules = dplyr::na_if(proxy_rules, "")
      )

    studies_db$trait_proxy_groups$data <- trait_deduplication |>
      dplyr::filter(!is.na(proxy_group_name)) |>
      dplyr::distinct(name = proxy_group_name) |>
      dplyr::arrange(name) |>
      resolve_ids_for_table(
        studies_db$trait_proxy_groups$existing_ids,
        studies_db$trait_proxy_groups$persist_id_from
      ) |>
      dplyr::select(get_table_column_names(studies_db$trait_proxy_groups))

    studies_db$trait_duplicates$data <- trait_deduplication |>
      dplyr::left_join(
        dplyr::rename(studies_db$trait_proxy_groups$data, proxy_group_id = id),
        by = c("proxy_group_name" = "name")
      ) |>
      dplyr::arrange(trait_id) |>
      dplyr::select(get_table_column_names(studies_db$trait_duplicates))
  } else {
    message("WARNING: ", trait_deduplication_file, " not found, trait_duplicates table will be empty")
    studies_db$trait_proxy_groups$data <- tibble::tibble(id = integer(), name = character())
    studies_db$trait_duplicates$data <- tibble::tibble(
      trait_id = integer(), duplicate_group = integer(), is_representative = logical(),
      match_rules = character(), proxy_group_id = integer(), proxy_rules = character()
    )
  }

  studies_db$studies$data <- studies_db$studies$data |>
    dplyr::left_join(traits_subset, by = c("trait" = "pipeline_id"))

  studies_db$studies$data <- studies_db$studies$data |>
    dplyr::select(get_table_column_names(studies_db$studies))

  gene_subset <- studies_db$gene_annotations$data |>
    dplyr::select(ensembl_id, id) |>
    dplyr::rename(gene_id = id)

  studies_db$variant_annotations$data <- vroom::vroom(
    file.path(variant_annotation_dir, "vep_annotations_hg38.tsv.gz"),
    show_col_types = F
  ) |>
    resolve_ids_for_table(
      studies_db$variant_annotations$existing_ids,
      studies_db$variant_annotations$persist_id_from
    ) |>
    dplyr::left_join(gene_subset, by = c("gene" = "ensembl_id")) |>
    dplyr::mutate(snp = trimws(snp)) |>
    dplyr::mutate(rsid = sub(",.*", "", rsid)) |>
    dplyr::select(get_table_column_names(studies_db$variant_annotations))

  studies_db$study_extractions$data <- studies_db$study_extractions$data |>
    format_study_extractions(studies_db)

  studies_db$coloc_groups$data <- vroom::vroom(
    file.path(args$results_dir, "coloc_clustered_results.tsv.gz"),
    show_col_types = F
  ) |>
    format_clustered_colocs(studies_db)

  studies_db$rare_results$data <- vroom::vroom(
    file.path(args$results_dir, "rare_results.tsv.gz"),
    show_col_types = F
  ) |>
    dplyr::rename_with(tolower) |>
    format_rare_results(studies_db)

  studies_db <- load_pathway_tables(studies_db)

  # Pleiotropy tables are populated after high LD variants are merged, so they use the final coloc_groups variant ids
  pleiotropy_tables <- c("variant_pleiotropy", "gene_pleiotropy")
  lapply(
    studies_db[!names(studies_db) %in% pleiotropy_tables],
    \(table) DBI::dbAppendTable(studies_conn, table$name, table$data)
  )

  return(studies_db)
}


format_study_extractions <- function(study_extractions, studies_db) {
  # Resolves known_gene / situated_gene (symbols, sometimes outdated HGNC names)
  # to gene ids via current symbols + aliases
  gene_name_lookup <- studies_db$gene_annotations$data |>
    dplyr::select(id, ensembl_id, gene) |>
    dplyr::left_join(
      vroom::vroom(file.path(variant_annotation_dir, "gene_info.tsv"), show_col_types = F) |>
        dplyr::select(ensembl_id, gene_alias),
      by = "ensembl_id"
    ) |>
    build_gene_name_lookup()

  variant_annotations_subset <- studies_db$variant_annotations$data |>
    dplyr::select(snp, display_snp, rsid, id) |>
    dplyr::rename(variant_id = id)

  studies_subset <- studies_db$studies$data |>
    dplyr::select(study_name, id) |>
    dplyr::rename(study_id = id)

  duplicate_studies <- studies_db$studies$data[duplicated(studies_db$studies$data$study_name), ]
  if (nrow(duplicate_studies) > 0) {
    vroom::vroom_write(duplicate_studies, file.path(args$results_dir, "duplicate_studies.tsv"))
    stop(
      "ERROR: Found ", nrow(duplicate_studies),
      " rows with duplicate study_name values.  Saving to current results dir"
    )
  }

  duplicate_snps <- studies_db$variant_annotations$data[duplicated(studies_db$variant_annotations$data$snp), ]
  if (nrow(duplicate_snps) > 0) {
    vroom::vroom_write(duplicate_snps, file.path(args$results_dir, "duplicate_snps.tsv"))
    stop(
      "ERROR: Found ", nrow(duplicate_snps),
      " rows with duplicate display_snp values.  Saving to current results dir"
    )
  }

  duplicate_genes <- studies_db$gene_annotations$data[duplicated(studies_db$gene_annotations$data$gene), ]
  if (nrow(duplicate_genes) > 0) {
    vroom::vroom_write(duplicate_genes, file.path(args$results_dir, "duplicate_genes.tsv"))
    stop("ERROR: Found ", nrow(duplicate_genes), " rows with duplicate gene values.  Saving to current results dir")
  }

  ld_blocks_subset <- studies_db$ld_blocks$data |>
    dplyr::select(ld_block, id) |>
    dplyr::rename(ld_block_id = id)

  study_extractions <- study_extractions |>
    dplyr::filter(is.na(ignore) | ignore == F) |>
    resolve_ids_for_table(studies_db$study_extractions$existing_ids, studies_db$study_extractions$persist_id_from) |>
    dplyr::mutate(
      file = sub(data_dir, "", file),
      svg_file = sub(data_dir, "", svg_file),
      file_with_lbfs = sub(data_dir, "", file_with_lbfs),
      snp = trimws(snp)
    ) |>
    dplyr::rename(gene = known_gene) |>
    dplyr::left_join(studies_subset, by = c("study" = "study_name")) |>
    dplyr::left_join(ld_blocks_subset, by = "ld_block") |>
    dplyr::left_join(gene_name_lookup, by = c("situated_gene" = "gene_name")) |>
    dplyr::rename(situated_gene_id = gene_id) |>
    dplyr::left_join(gene_name_lookup, by = c("gene" = "gene_name")) |>
    dplyr::left_join(variant_annotations_subset, by = "snp") |>
    populate_missing_row_ids("id") |>
    dplyr::select(get_table_column_names(studies_db$study_extractions))

  duplicates <- study_extractions[duplicated(study_extractions$unique_study_id), ]

  if (nrow(duplicates) > 0) {
    vroom::vroom_write(duplicates, file.path(args$results_dir, "duplicate_study_extractions.tsv"))
    stop(
      "ERROR: Found ", nrow(duplicates),
      " rows with duplicate unique_study_id values.  Saving to current results dir"
    )
  }

  missing_snps <- study_extractions |>
    dplyr::filter(is.na(variant_id) | is.null(variant_id) | is.na(study_id) | is.null(study_id))

  if (nrow(missing_snps) > 0) {
    message(
      "WARNING: Found ", nrow(missing_snps),
      " rows with missing variant_id values.  Removing study extractions with missing variant_id values"
    )
    vroom::vroom_write(missing_snps, file.path(args$results_dir, "missing_snps_in_study_extractions.tsv"))
    study_extractions <- study_extractions[
      !is.na(study_extractions$variant_id) &
        !is.null(study_extractions$variant_id) &
        !is.na(study_extractions$study_id) &
        !is.null(study_extractions$study_id),
    ]
  }

  return(study_extractions)
}

format_clustered_colocs <- function(clustered_colocs, studies_db) {
  study_extractions_subset <- studies_db$study_extractions$data |>
    dplyr::select(id, study_id, unique_study_id, ld_block_id, situated_gene_id) |>
    dplyr::rename(study_extraction_id = id)

  variant_annotations_subset <- studies_db$variant_annotations$data |>
    dplyr::select(snp, id) |>
    dplyr::rename(variant_id = id)

  clustered_colocs <- clustered_colocs |>
    dplyr::arrange(coloc_group_id) |>
    dplyr::left_join(study_extractions_subset, by = c("unique_study_id" = "unique_study_id")) |>
    dplyr::left_join(variant_annotations_subset, by = "snp")

  missing_stuff <- clustered_colocs |>
    dplyr::filter(is.na(study_extraction_id) | is.na(variant_id))

  if (nrow(missing_stuff) > 0) {
    message(
      "WARNING: Found ", nrow(missing_stuff),
      " rows with missing study_extraction_id or variant_id values.  Removing rows with missing data."
    )
    vroom::vroom_write(missing_stuff, file.path(args$results_dir, "missing_stuff_in_clustered_colocs.tsv"))
    clustered_colocs <- clustered_colocs[
      !is.na(clustered_colocs$study_extraction_id) &
        !is.na(clustered_colocs$variant_id),
    ]
  }

  clustered_colocs <- clustered_colocs |>
    dplyr::select(get_table_column_names(studies_db$coloc_groups)) |>
    dplyr::arrange(coloc_group_id)

  return(clustered_colocs)
}

format_rare_results <- function(rare_results, studies_db) {
  study_extractions_subset <- studies_db$study_extractions$data |>
    dplyr::select(id, unique_study_id, ld_block_id, study_id, gene_id, situated_gene_id) |>
    dplyr::rename(study_extraction_id = id)

  variant_annotations_subset <- studies_db$variant_annotations$data |>
    dplyr::select(snp, id) |>
    dplyr::rename(variant_id = id)

  gene_annotations_subset <- studies_db$gene_annotations$data |>
    dplyr::select(gene, id) |>
    dplyr::rename(situated_gene_id = id)

  rare_results <- rare_results |>
    dplyr::mutate(rare_result_group_id = seq_len(dplyr::n())) |>
    tidyr::separate_rows(traits, genes, files, sep = ", ") |>
    dplyr::rename(unique_study_id = traits, gene = genes) |>
    dplyr::mutate(
      candidate_snp = trimws(candidate_snp),
      unique_study_id = trimws(unique_study_id),
      gene = trimws(gene),
      files = trimws(files)
    ) |>
    dplyr::left_join(study_extractions_subset, by = "unique_study_id") |>
    dplyr::left_join(variant_annotations_subset, by = c("candidate_snp" = "snp"), relationship = "many-to-many")

  missing_study_extractions <- rare_results |>
    dplyr::filter(is.na(study_extraction_id) | is.na(variant_id) | is.na(study_id))

  if (nrow(missing_study_extractions) > 0) {
    message(
      "WARNING: Found ", nrow(missing_study_extractions),
      " rows with missing study extractions.  Saving to current results dir"
    )
    vroom::vroom_write(
      missing_study_extractions,
      file.path(args$results_dir, "missing_study_extractions_in_rare_results.tsv")
    )
    rare_results <- rare_results[
      !is.na(rare_results$study_extraction_id) &
        !is.na(rare_results$variant_id) &
        !is.na(rare_results$study_id),
    ]
  }

  rare_results <- rare_results |>
    dplyr::select(get_table_column_names(studies_db$rare_results)) |>
    dplyr::arrange(rare_result_group_id)

  return(rare_results)
}

create_wide_tables <- function(studies_conn) {
  safe_lapply(additional_studies_tables, function(table) {
    DBI::dbExecute(studies_conn, table$query)
    DBI::dbExecute(studies_conn, table$indexes)
    return()
  })

  # specific alteration of source_url for opengwas studies
  coloc_groups_wide <- DBI::dbGetQuery(
    studies_conn,
    "SELECT DISTINCT coloc_groups_wide.source_url, coloc_groups_wide.study_id, studies.study_name
     FROM coloc_groups_wide
     JOIN studies ON coloc_groups_wide.study_id = studies.id"
  )
  is_opengwas <- startsWith(coloc_groups_wide$source_url, "https://opengwas.io/")
  if (any(is_opengwas)) {
    og <- coloc_groups_wide[is_opengwas, ]
    og$source_url <- paste0(
      "https://opengwas.io/datasets/",
      vapply(og$study_name, replace_except_first_two_dashes, character(1))
    )
    DBI::dbExecute(
      studies_conn,
      "UPDATE coloc_groups_wide SET source_url = ? WHERE study_id = ?",
      list(og$source_url, og$study_id)
    )
  }
  return()
}

format_pleiotropy_scores <- function(studies_db) {
  studies_subset <- studies_db$studies$data |>
    dplyr::select(id, study_name, trait_id, gene_id, data_type) |>
    dplyr::rename(study_id = id)

  traits_subset <- studies_db$traits$data |>
    dplyr::select(id, trait_category) |>
    dplyr::rename(trait_id = id)

  gene_annotations_subset <- studies_db$gene_annotations$data |>
    dplyr::select(id, gene_biotype) |>
    dplyr::rename(gene_id = id)

  study_extractions_subset <- studies_db$study_extractions$data |>
    dplyr::select(id, min_p, cis_trans) |>
    dplyr::rename(study_extraction_id = id)

  pleiotropy_data <- studies_db$coloc_groups$data |>
    dplyr::left_join(studies_subset, by = "study_id") |>
    dplyr::left_join(traits_subset, by = "trait_id") |>
    dplyr::left_join(gene_annotations_subset, by = "gene_id") |>
    dplyr::left_join(study_extractions_subset, by = "study_extraction_id") |>
    dplyr::filter(data_type != data_types$methylation) |>
    dplyr::filter(gene_biotype == "protein_coding" | is.na(gene_biotype))

  # cis scores leave out trans QTLs, cis_trans scores keep everything (phenotypes have no cis_trans)
  trans_only <- cis_trans$trans_only
  pleiotropy_data_cis <- pleiotropy_data |>
    dplyr::filter(is.na(cis_trans) | cis_trans != trans_only)

  pleiotropy_data_gws <- pleiotropy_data |>
    dplyr::filter(min_p <= genome_wide_p_value_threshold)

  pleiotropy_data_cis_gws <- pleiotropy_data_cis |>
    dplyr::filter(min_p <= genome_wide_p_value_threshold)

  summarise_variant_pleiotropy <- function(data, suffix) {
    return(data |>
      dplyr::group_by(variant_id) |>
      dplyr::summarise(
        distinct_trait_categories = dplyr::n_distinct(trait_category, na.rm = TRUE),
        distinct_protein_coding_genes = dplyr::n_distinct(gene_id, na.rm = TRUE)
      ) |>
      dplyr::rename_with(\(name) paste0(name, suffix), -variant_id))
  }

  studies_db$variant_pleiotropy$data <- pleiotropy_data |>
    dplyr::distinct(variant_id) |>
    dplyr::left_join(summarise_variant_pleiotropy(pleiotropy_data_cis_gws, "_cis_gws"), by = "variant_id") |>
    dplyr::left_join(summarise_variant_pleiotropy(pleiotropy_data_cis, "_cis_all"), by = "variant_id") |>
    dplyr::left_join(summarise_variant_pleiotropy(pleiotropy_data_gws, "_cis_trans_gws"), by = "variant_id") |>
    dplyr::left_join(summarise_variant_pleiotropy(pleiotropy_data, "_cis_trans_all"), by = "variant_id") |>
    dplyr::mutate(dplyr::across(-variant_id, \(count) dplyr::coalesce(count, 0L))) |>
    dplyr::select(get_table_column_names(studies_db$variant_pleiotropy))

  # A gene's score comes from the coloc groups its own QTL is in
  summarise_gene_pleiotropy <- function(data, suffix) {
    gene_coloc_groups <- data |>
      dplyr::filter(!is.na(gene_id)) |>
      dplyr::select(gene_id, coloc_group_id) |>
      dplyr::distinct()

    gene_pleiotropy_joined <- gene_coloc_groups |>
      dplyr::left_join(data, by = "coloc_group_id", suffix = c("", "_other"))

    gene_pleiotropy <- gene_pleiotropy_joined |>
      dplyr::group_by(gene_id) |>
      dplyr::summarise(
        distinct_trait_categories = dplyr::n_distinct(trait_category, na.rm = TRUE),
        .groups = "drop"
      ) |>
      dplyr::left_join(
        gene_pleiotropy_joined |>
          dplyr::filter((gene_biotype == "protein_coding" | is.na(gene_biotype)), gene_id_other != gene_id) |>
          dplyr::group_by(gene_id) |>
          dplyr::summarise(
            distinct_protein_coding_genes = dplyr::n_distinct(gene_id_other, na.rm = TRUE),
            .groups = "drop"
          ),
        by = "gene_id"
      ) |>
      dplyr::rename_with(\(name) paste0(name, suffix), -gene_id)

    return(gene_pleiotropy)
  }

  studies_db$gene_pleiotropy$data <- pleiotropy_data |>
    dplyr::filter(!is.na(gene_id)) |>
    dplyr::distinct(gene_id) |>
    dplyr::left_join(summarise_gene_pleiotropy(pleiotropy_data_cis_gws, "_cis_gws"), by = "gene_id") |>
    dplyr::left_join(summarise_gene_pleiotropy(pleiotropy_data_cis, "_cis_all"), by = "gene_id") |>
    dplyr::left_join(summarise_gene_pleiotropy(pleiotropy_data_gws, "_cis_trans_gws"), by = "gene_id") |>
    dplyr::left_join(summarise_gene_pleiotropy(pleiotropy_data, "_cis_trans_all"), by = "gene_id") |>
    dplyr::mutate(dplyr::across(-gene_id, \(count) dplyr::coalesce(count, 0L))) |>
    dplyr::select(get_table_column_names(studies_db$gene_pleiotropy))

  return(studies_db)
}

load_data_into_coloc_pairs_db <- function(coloc_pairs_full_conn, coloc_pairs_significant_conn, studies_db) {
  # Only read the columns needed for the coloc pairs tables, the file can have ~1B rows
  pairwise_colocs <- data.table::fread(
    file.path(args$results_dir, "coloc_pairwise_results.tsv.gz"),
    select = c(
      "unique_study_a", "unique_study_b", "ignore",
      "PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf",
      "false_positive", "false_negative"
    ),
    showProgress = FALSE
  )
  pairwise_colocs <- pairwise_colocs[!is.na(PP.H4.abf) & ignore == FALSE]
  print(paste("Found", nrow(pairwise_colocs), "pairwise colocs"))

  study_extractions_subset <- studies_db$study_extractions$data |>
    dplyr::select(id, unique_study_id, ld_block_id) |>
    dplyr::rename(study_extraction_id = id) |>
    data.table::as.data.table()

  data.table::setkey(pairwise_colocs, unique_study_a)
  data.table::setkey(study_extractions_subset, unique_study_id)
  pairwise_colocs <- study_extractions_subset[pairwise_colocs, on = "unique_study_id==unique_study_a"]
  data.table::setnames(
    pairwise_colocs,
    c("study_extraction_id", "ld_block_id"),
    c("study_extraction_a_id", "ld_block_id_a")
  )

  data.table::setkey(pairwise_colocs, unique_study_b)
  pairwise_colocs <- study_extractions_subset[pairwise_colocs, on = "unique_study_id==unique_study_b"]
  data.table::setnames(
    pairwise_colocs,
    c("study_extraction_id", "ld_block_id"),
    c("study_extraction_b_id", "ld_block_id_b")
  )
  data.table::setnames(
    pairwise_colocs,
    c("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"),
    c("h0", "h1", "h2", "h3", "h4")
  )

  pairwise_colocs[, ld_block_id := ld_block_id_a]
  pairwise_colocs[, c("ld_block_id_a", "ld_block_id_b") := NULL]

  print(paste("Found", nrow(pairwise_colocs), "pairwise colocs after joining study extractions"))

  missing_study_extractions <- pairwise_colocs[is.na(study_extraction_a_id) | is.na(study_extraction_b_id)]
  if (nrow(missing_study_extractions) > 0) {
    message(
      "WARNING: Found ", nrow(missing_study_extractions),
      " rows with missing study extractions. Removing rows with missing data."
    )
    data.table::fwrite(
      missing_study_extractions,
      file.path(args$results_dir, "missing_study_extractions_in_pairwise_colocs.tsv")
    )
    pairwise_colocs <- pairwise_colocs[!is.na(study_extraction_a_id) & !is.na(study_extraction_b_id)]
  }

  # Select and sort in place rather than with dplyr, to avoid copying the full table
  coloc_pairs_full_columns <- get_table_column_names(coloc_pairs_full_table)
  pairwise_colocs[, setdiff(names(pairwise_colocs), coloc_pairs_full_columns) := NULL]
  data.table::setcolorder(pairwise_colocs, coloc_pairs_full_columns)
  data.table::setorder(pairwise_colocs, study_extraction_a_id, study_extraction_b_id)

  DBI::dbAppendTable(coloc_pairs_full_conn, coloc_pairs_full_table$name, pairwise_colocs)

  significant_colocs <- pairwise_colocs[h4 > posterior_prob_threshold_minimum]
  print(paste("Found", nrow(significant_colocs), "significant pairwise colocs"))

  study_extraction_snp_map <- studies_db$coloc_groups$data |>
    dplyr::select(study_extraction_id, variant_id) |>
    dplyr::distinct()

  significant_colocs <- significant_colocs |>
    dplyr::left_join(study_extraction_snp_map, by = c("study_extraction_a_id" = "study_extraction_id")) |>
    dplyr::select(get_table_column_names(coloc_pairs_significant_table)) |>
    dplyr::arrange(variant_id, study_extraction_a_id, study_extraction_b_id)

  DBI::dbAppendTable(coloc_pairs_significant_conn, coloc_pairs_significant_table$name, significant_colocs)

  # print(paste('Found', nrow(significant_colocs), 'pairwise colocs after selecting columns'))
  # significant_colocs_filtered <- significant_colocs |>
  #   dplyr::filter(!is.na(variant_id))
  # print(paste('Found', nrow(significant_colocs_filtered),
  #   'significant pairwise colocs after filtering things not found in coloc groups'))


  # significant_colocs_chunk_info <- split_large_dataframe_into_chunks(significant_colocs, "variant_id")
  # DBI::dbExecute(coloc_pairs_significant_conn, coloc_pairs_significant_db$coloc_pairs_metadata$query)

  # DBI::dbAppendTable(coloc_pairs_significant_conn, coloc_pairs_significant_db$coloc_pairs_metadata$name,
  #   data.frame(
  #     start_variant_id = significant_colocs_chunk_info$dataframe_metadata$start_variant_id,
  #     stop_variant_id = significant_colocs_chunk_info$dataframe_metadata$end_variant_id,
  #     coloc_pairs_table_name = glue::glue("coloc_pairs_{1:nrow(significant_colocs_chunk_info$dataframe_metadata)}")
  #   )
  # )

  # lapply(seq_along(significant_colocs_chunk_info$dataframe_chunks), function(i) {
  #   table_chunk_name <- glue::glue("coloc_pairs_{i}")
  #   create_table_query <- sub("table_name", table_chunk_name, coloc_pairs_significant_db$coloc_pairs$query)
  #   DBI::dbExecute(coloc_pairs_significant_conn, create_table_query)

  #   indexes_query <- gsub("table_name", table_chunk_name, coloc_pairs_significant_db$coloc_pairs$indexes)
  #   DBI::dbExecute(coloc_pairs_significant_conn, indexes_query)

  # DBI::dbAppendTable(
  #   coloc_pairs_significant_conn,
  #   table_chunk_name,
  #   significant_colocs_chunk_info$dataframe_chunks[[i]]
  # )
  #   message('Added ', nrow(significant_colocs_chunk_info$dataframe_chunks[[i]]), ' rows to ', table_chunk_name)
  # })
  return()
}

# Find relevant snps: all coloc SNPs, all rare association SNPs and all
# finemapped SNPs that colocalise with nothing (at genome wide significance)
find_relevant_snps <- function(studies_db) {
  variant_annotations_subset <- data.table::as.data.table(
    studies_db$variant_annotations$data
  )[, .(candidate_snp = snp, variant_id = id)]
  ld_blocks_subset <- data.table::as.data.table(studies_db$ld_blocks$data)[, .(ld_block, ld_block_id = id)]
  studies_subset <- data.table::as.data.table(studies_db$studies$data)[, .(variant_type, study_name, study_id = id)]

  colocalising_snps <- data.table::as.data.table(studies_db$coloc_groups$data)[, .(variant_id, study_id, ld_block_id)]
  colocalising_snps <- unique(colocalising_snps)
  colocalising_snps <- variant_annotations_subset[colocalising_snps, on = "variant_id"]
  colocalising_snps <- ld_blocks_subset[colocalising_snps, on = "ld_block_id"]
  colocalising_snps <- studies_subset[colocalising_snps, on = "study_id"]
  colocalising_snps$variant_type <- variant_types$common
  colocalising_snps$study_id <- NULL


  rare_results_snps <- data.table::as.data.table(studies_db$rare_results$data)[, .(variant_id, study_id, ld_block_id)]
  rare_results_snps <- unique(rare_results_snps)
  rare_results_snps <- variant_annotations_subset[rare_results_snps, on = "variant_id"]
  rare_results_snps <- ld_blocks_subset[rare_results_snps, on = "ld_block_id"]
  rare_results_snps <- studies_subset[rare_results_snps, on = "study_id"]
  rare_results_snps$variant_type <- variant_types$rare_exome
  rare_results_snps$study_id <- NULL

  study_extractions_snps <- data.table::as.data.table(
    studies_db$study_extractions$data
  )[, .(id, min_p, variant_id, study_id, ld_block_id)]
  study_extractions_snps <- unique(study_extractions_snps)
  study_extractions_snps <- study_extractions_snps[min_p <= lowest_p_value_threshold]
  study_extractions_snps <- variant_annotations_subset[study_extractions_snps, on = "variant_id"]
  study_extractions_snps <- ld_blocks_subset[study_extractions_snps, on = "ld_block_id"]
  study_extractions_snps <- studies_subset[study_extractions_snps, on = "study_id"]
  study_extractions_snps$study_id <- NULL
  study_extractions_snps$id <- NULL
  study_extractions_snps$min_p <- NULL

  message(
    "Found ",
    nrow(colocalising_snps), " colocalising SNPs, ",
    nrow(rare_results_snps), " rare SNPs, ",
    nrow(study_extractions_snps), " non-colocalising SNPs "
  )

  relevant_snps <- dplyr::bind_rows(colocalising_snps, rare_results_snps)

  return(
    list(
      association_snps = relevant_snps,
      study_extractions_snps = study_extractions_snps
    )
  )
}

load_data_into_ld_db <- function(ld_conn, studies_db, all_relevant_snps) {
  all_relevant_snps <- all_relevant_snps$association_snps[variant_type == variant_types$common]
  relevant_ld_blocks <- unique(studies_db$study_extractions$data$ld_block)

  ld_data <- parallel::mclapply(relevant_ld_blocks, mc.cores = 20, \(relevant_ld_block) {
    gc()
    return(tryCatch(
      {
        relevant_snps <- data.table::as.data.table(all_relevant_snps)[ld_block == relevant_ld_block]
        generate_ld_obj(relevant_ld_block, relevant_snps$candidate_snp)
      },
      error = function(e) {
        message("Error generating LD object for ", relevant_ld_block, " - ", e)
        throw(e)
        return()
      }
    ))
  }) |> data.table::rbindlist(fill = TRUE)

  variant_annotations_subset_lead <- data.table::as.data.table(
    studies_db$variant_annotations$data
  )[, .(snp, lead_flipped = flipped, lead_variant_id = id)]
  variant_annotations_subset_variant <- data.table::as.data.table(
    studies_db$variant_annotations$data
  )[, .(snp, variant_flipped = flipped, proxy_variant_id = id)]

  ld_data <- variant_annotations_subset_lead[ld_data, on = c("snp" = "lead")]
  ld_data <- variant_annotations_subset_variant[ld_data, on = c("snp" = "variant")]

  ld_blocks_for_ld_table <- data.table::as.data.table(studies_db$ld_blocks$data)[, .(ld_block, ld_block_id = id)]
  ld_data <- ld_blocks_for_ld_table[ld_data, on = "ld_block"]

  ld_data$r <- ld_data$r * ifelse(ld_data$lead_flipped, -1, 1) * ifelse(ld_data$variant_flipped, -1, 1)

  ld_data <- ld_data[, .(lead_variant_id, proxy_variant_id, ld_block_id, r)]
  ld_data <- ld_data[order(lead_variant_id, proxy_variant_id)]

  DBI::dbAppendTable(ld_conn, ld_table$name, ld_data)
  return()
}

generate_ld_obj <- function(ld_block, snps) {
  message("Generating LD object for ", ld_block)
  ld_paths <- ld_block_file_paths(ld_block)
  ld_file <- ld_paths$ld_matrix_vcor
  ld_vars_file <- ld_paths$ld_matrix_vars

  ld <- data.table::fread(ld_file, header = FALSE, showProgress = FALSE)
  ldvars <- data.table::fread(ld_vars_file, sep = " ", header = FALSE, showProgress = FALSE)

  data.table::setnames(ld, ldvars$V1)
  ld[, lead := ldvars$V1]
  ind <- which(ldvars$V1 %in% snps)
  ld <- ld[ind]

  ld_long <- data.table::melt(ld, id.vars = "lead", variable.name = "variant", value.name = "r")
  ld_long <- ld_long[r^2 > 0.8 | variant %in% ld$lead]
  ld_long <- ld_long[lead != variant]
  ld_long[, ld_block := ld_block]

  return(ld_long)
}

match_causal_snps_in_high_ld <- function(ld_conn, studies_conn, studies_db) {
  r2_threshold <- 0.99
  causal_snps <- unique(DBI::dbGetQuery(studies_conn, "SELECT DISTINCT variant_id FROM coloc_groups"))

  formatted_variant_ids <- paste0(unique(causal_snps$variant_id), collapse = ",")
  snp_pair_ld_scores <- DBI::dbGetQuery(ld_conn, glue::glue("SELECT lead_variant_id, proxy_variant_id
    FROM ld
    WHERE lead_variant_id IN ({formatted_variant_ids})
    AND proxy_variant_id IN ({formatted_variant_ids})
    AND r*r >= {r2_threshold}"))

  # Ensure only unique, non-redundant pairs are used for the undirected graph
  ld_edges <- snp_pair_ld_scores |>
    dplyr::rowwise() |>
    dplyr::mutate(s1 = min(lead_variant_id, proxy_variant_id), s2 = max(lead_variant_id, proxy_variant_id)) |>
    dplyr::ungroup() |>
    dplyr::distinct(s1, s2) |>
    dplyr::select(s1, s2)

  snp_graph <- igraph::graph_from_data_frame(ld_edges, directed = FALSE)
  clusters <- igraph::components(snp_graph)
  snp_mapping_intermediate <- tibble::tibble(
    variant_id = as.integer(names(clusters$membership)),
    cluster_id = clusters$membership
  )

  snp_mapping <- snp_mapping_intermediate |>
    dplyr::group_by(cluster_id) |>
    dplyr::mutate(representative_variant_id = min(variant_id)) |>
    dplyr::ungroup() |>
    dplyr::select(variant_id, representative_variant_id)

  studies_db$coloc_groups$data <- studies_db$coloc_groups$data |>
    dplyr::left_join(snp_mapping, by = "variant_id") |>
    dplyr::mutate(variant_id = dplyr::coalesce(representative_variant_id, variant_id)) |>
    dplyr::select(-representative_variant_id)

  # Update the DuckDB coloc_groups table
  DBI::dbExecute(studies_conn, "DROP TABLE coloc_groups")
  DBI::dbExecute(studies_conn, studies_db$coloc_groups$query)
  DBI::dbAppendTable(studies_conn, "coloc_groups", studies_db$coloc_groups$data)

  studies_db <- format_pleiotropy_scores(studies_db)
  DBI::dbAppendTable(studies_conn, "variant_pleiotropy", studies_db$variant_pleiotropy$data)
  DBI::dbAppendTable(studies_conn, "gene_pleiotropy", studies_db$gene_pleiotropy$data)

  return(studies_db)
}

load_data_into_associations_db <- function(
  associations_conn,
  associations_specific_conn,
  studies_db,
  all_relevant_snps,
  staging_db_file
) {
  association_chunk_size <- 5000000
  ld_block_batch_size <- 100

  all_joined_snps <- dplyr::bind_rows(all_relevant_snps$association_snps, all_relevant_snps$study_extractions_snps)
  relevant_snps_per_ld_block <- split(all_joined_snps, all_joined_snps$ld_block)

  # Prepared once here, as copying and joining all ~13M variants again for every LD block took several seconds each
  variant_annotations_subset <- data.table::as.data.table(
    studies_db$variant_annotations$data
  )[snp %in% all_joined_snps$candidate_snp, .(snp, flipped, variant_id = id)]
  data.table::setkey(variant_annotations_subset, snp)
  studies_subset <- data.table::as.data.table(studies_db$studies$data)[, .(study_name, study_id = id)]
  data.table::setkey(studies_subset, study_name)

  # General associations are too many to hold in memory at once, so each batch of LD blocks is appended to a
  # staging DB, which is then split into associations_N tables by variant_id. The staging DB is a separate file,
  # as DuckDB does not shrink a DB file after a table is dropped
  if (file.exists(staging_db_file)) file.remove(staging_db_file)
  staging_conn <- duckdb::dbConnect(duckdb::duckdb(shared_home = TRUE), staging_db_file)
  staging_table_name <- associations_db$associations_staging$name
  DBI::dbExecute(staging_conn, associations_db$associations_staging$query)

  ld_blocks_with_snps <- names(relevant_snps_per_ld_block)
  ld_block_batches <- split(ld_blocks_with_snps, ceiling(seq_along(ld_blocks_with_snps) / ld_block_batch_size))

  specific_associations <- lapply(seq_along(ld_block_batches), function(batch_number) {
    message("Extracting associations for LD block batch ", batch_number, " of ", length(ld_block_batches))
    # Largest LD blocks first, each given to the next free worker, so none are left waiting on a large block at the end
    ld_blocks <- ld_block_batches[[batch_number]]
    imputed_studies_files <- vapply(ld_blocks, \(ld_block) ld_block_file_paths(ld_block)$imputed_studies, character(1))
    largest_first <- order(file.size(imputed_studies_files), decreasing = TRUE)
    ld_blocks <- ld_blocks[largest_first]
    associations <- parallel::mclapply(ld_blocks, mc.cores = 24, mc.preschedule = FALSE, \(current_ld_block) {
      relevant_snps <- relevant_snps_per_ld_block[[current_ld_block]]
      study_extractions_snps <- all_relevant_snps$study_extractions_snps[
        all_relevant_snps$study_extractions_snps$ld_block == current_ld_block
      ]
      association_snps <- all_relevant_snps$association_snps[
        all_relevant_snps$association_snps$ld_block == current_ld_block
      ]
      message(
        "Processing ld_block: ", current_ld_block, " - ",
        nrow(study_extractions_snps), " study extraction SNPs, ",
        nrow(association_snps), " association SNPs"
      )

      associations <- extract_associations_for_ld_block(
        current_ld_block,
        study_extractions_snps,
        association_snps,
        variant_annotations_subset,
        studies_subset
      )
      return(associations)
    })
    # Back in LD block order, as the first row is kept when a SNP was extracted from two LD blocks
    associations[largest_first] <- associations

    associations <- associations[!sapply(associations, is.null)]
    associations <- data.table::rbindlist(associations, fill = TRUE)
    if (nrow(associations) == 0) {
      return(NULL)
    }

    associations <- flip_alleles(associations, associations$flipped)
    associations <- associations[, .(variant_id, study_id, beta = BETA, se = SE, imputed, p, eaf = EAF, general)]
    associations <- unique(associations, by = c("variant_id", "study_id", "general"))

    original_num_rows <- nrow(associations)
    associations <- associations[!is.na(beta) & !is.na(se) & !is.na(p) & !is.na(eaf)]
    message("Removed ", original_num_rows - nrow(associations), " rows with missing values")

    DBI::dbAppendTable(
      staging_conn,
      staging_table_name,
      associations[general == TRUE, .(variant_id, study_id, beta, se, p, eaf, imputed)]
    )
    return(associations[general == FALSE, .(variant_id, study_id, beta, se, imputed, p, eaf)])
  })

  # Writing specific associations to specific DB
  associations_specific <- data.table::rbindlist(specific_associations)
  associations_specific <- unique(associations_specific, by = c("variant_id", "study_id"))
  associations_specific <- associations_specific[order(variant_id, study_id)]
  create_table_query <- sub("table_name", associations_db$associations$name, associations_db$associations$query)
  DBI::dbExecute(associations_specific_conn, create_table_query)
  DBI::dbAppendTable(associations_specific_conn, associations_db$associations$name, associations_specific)

  # Writing general associations to full DB, in chunks of whole variants
  variant_counts <- DBI::dbGetQuery(staging_conn, glue::glue(
    "SELECT variant_id, COUNT(*) AS n FROM {staging_table_name} GROUP BY variant_id ORDER BY variant_id"
  ))
  DBI::dbDisconnect(staging_conn, shutdown = TRUE)
  variant_counts$chunk <- (cumsum(variant_counts$n) - 1) %/% association_chunk_size + 1
  association_chunks <- variant_counts |>
    dplyr::group_by(chunk) |>
    dplyr::summarise(start_variant_id = min(variant_id), stop_variant_id = max(variant_id)) |>
    dplyr::mutate(associations_table_name = paste0("associations_", chunk))

  DBI::dbExecute(associations_conn, associations_db$associations_metadata$query)
  DBI::dbAppendTable(
    associations_conn,
    associations_db$associations_metadata$name,
    dplyr::select(association_chunks, start_variant_id, stop_variant_id, associations_table_name)
  )

  DBI::dbExecute(associations_conn, glue::glue("ATTACH '{staging_db_file}' AS staging (READ_ONLY)"))
  lapply(seq_len(nrow(association_chunks)), function(i) {
    table_chunk_name <- association_chunks$associations_table_name[i]
    create_table_query <- sub("table_name", table_chunk_name, associations_db$associations$query)
    DBI::dbExecute(associations_conn, create_table_query)
    # a SNP on the boundary of 2 LD blocks can be extracted from both, so only one row per variant and study is kept
    num_rows <- DBI::dbExecute(associations_conn, glue::glue(
      "INSERT INTO {table_chunk_name} (variant_id, study_id, beta, se, p, eaf, imputed)
      SELECT DISTINCT ON (variant_id, study_id) variant_id, study_id, beta, se, p, eaf, imputed
      FROM staging.{staging_table_name}
      WHERE variant_id BETWEEN {association_chunks$start_variant_id[i]} AND {association_chunks$stop_variant_id[i]}
      ORDER BY variant_id, study_id"
    ))
    message("Added ", num_rows, " rows to ", table_chunk_name)
    return()
  })

  DBI::dbExecute(associations_conn, "DETACH staging")
  file.remove(staging_db_file)
  return()
}

extract_associations_for_ld_block <- function(
  ld_block,
  study_extractions_snps,
  association_snps,
  variant_annotations_subset,
  studies_subset
) {
  files_per_stream <- 500
  needed_cols <- c("SNP", "BETA", "SE", "P", "EAF", "IMPUTED")

  # Keeps the needed columns of the SNPs listed for every file ("snp") or for one file ("file_number snp").
  # Columns are found from each file's header, as their order differs between files.
  # Fails if a row is cut short or a file is missing
  awk_program <- paste(
    "BEGIN {num_needed = split(needed_cols, needed, \" \"); print \"file_number\", \"snp\", \"beta\", \"se\", \"p\",",
    "\"eaf\", \"imputed\"}",
    "NR == FNR {snps[$1]; next}",
    "/(^|\\t)SNP(\\t|$)/ {file_number++; num_columns = NF; split(\"\", position);",
    "for (i = 1; i <= NF; i++) position[$i] = i; next}",
    "NF != num_columns {exit 1}",
    "($position[\"SNP\"] in snps) || ((file_number \" \" $position[\"SNP\"]) in snps) {row = file_number;",
    "for (i = 1; i <= num_needed; i++) {if (needed[i] in position) value = $position[needed[i]];",
    "else value = needed[i] == \"IMPUTED\" ? \"FALSE\" : \"NA\"; row = row OFS value}; print row}",
    "END {if (file_number != num_files) exit 1}"
  )

  return(tryCatch(
    {
      block_paths <- ld_block_file_paths(ld_block)
      imputed_studies_file <- block_paths$imputed_studies
      standard_studies_file <- block_paths$standardised_studies
      if (!file.exists(imputed_studies_file) && !file.exists(standard_studies_file)) {
        return(NULL)
      }

      imputed_studies <- data.table::data.table()
      if (file.exists(imputed_studies_file)) {
        imputed_studies <- data.table::fread(imputed_studies_file, showProgress = FALSE)
        imputed_studies <- imputed_studies[study %in% studies_subset$study_name]
      }

      rare_standardised_studies <- data.table::data.table()
      if (file.exists(standard_studies_file)) {
        standardised_studies <- data.table::fread(standard_studies_file, showProgress = FALSE)
        rare_standardised_studies <- standardised_studies[
          study %in% studies_subset$study_name &
            variant_type != variant_types$common
        ]
      }

      all_studies <- rbind(imputed_studies[, .(study, file)], rare_standardised_studies[, .(study, file)], fill = TRUE)
      if (nrow(all_studies) == 0) {
        return(NULL)
      }

      # Many files are read as one stream, as opening each of the ~15M files in R took most of the run time
      streams <- split(all_studies, ceiling(seq_len(nrow(all_studies)) / files_per_stream))
      extractions <- lapply(streams, function(studies) {
        studies[, file_number := seq_len(.N)]
        study_specific_snps <- studies[
          study_extractions_snps,
          .(file_number, candidate_snp),
          on = c("study" = "study_name"), nomatch = NULL, allow.cartesian = TRUE
        ]
        files_file <- tempfile(fileext = ".txt")
        snps_file <- tempfile(fileext = ".txt")
        writeLines(studies$file, files_file)
        writeLines(
          c(
            unique(association_snps$candidate_snp),
            paste(study_specific_snps$file_number, study_specific_snps$candidate_snp)
          ),
          snps_file
        )
        read_command <- paste(
          "xargs -d '\\n' -a", shQuote(files_file), "gzip -dc",
          "| awk -F '\\t' -v OFS='\\t'",
          "-v", shQuote(paste0("needed_cols=", paste(needed_cols, collapse = " "))),
          "-v", paste0("num_files=", nrow(studies)),
          shQuote(awk_program), shQuote(snps_file), "-"
        )

        stream_extractions <- tryCatch(
          {
            # pipefail, so a file that gzip can't fully read is an error too
            data.table::fread(
              cmd = paste("bash -o pipefail -c", shQuote(read_command)),
              colClasses = list(character = "snp"),
              showProgress = FALSE
            )
          },
          error = function(e) {
            message("Could not stream ", nrow(studies), " files in ", ld_block, ", reading them one at a time - ", e)
            return(NULL)
          }
        )
        unlink(c(files_file, snps_file))

        if (is.null(stream_extractions)) {
          stream_extractions <- lapply(studies$file_number, function(current_file) {
            return(tryCatch(
              {
                extractions <- data.table::fread(studies$file[current_file], showProgress = FALSE, nThread = 1)
                missing_cols <- setdiff(needed_cols, names(extractions))
                for (col in missing_cols) {
                  if (col == "IMPUTED") {
                    extractions[, (col) := FALSE]
                  } else {
                    extractions[, (col) := NA]
                  }
                }
                file_snps <- c(
                  association_snps$candidate_snp,
                  study_specific_snps[file_number == current_file]$candidate_snp
                )
                extractions <- extractions[SNP %in% file_snps, ..needed_cols]
                data.table::setnames(extractions, tolower(names(extractions)))
                extractions[, file_number := current_file]
                extractions
              },
              error = function(e) {
                message("Error processing file: ", studies$file[current_file], " - ", e)
                return(NULL)
              }
            ))
          }) |> data.table::rbindlist(use.names = TRUE)
        }
        if (nrow(stream_extractions) == 0) {
          return(NULL)
        }
        stream_extractions[, study_name := studies$study[file_number]]
        return(stream_extractions)
      }) |> data.table::rbindlist(use.names = TRUE)
      if (nrow(extractions) == 0) {
        return(NULL)
      }

      # Everything extracted is general, specific associations are the SNPs found for that study itself
      specific_extractions <- dplyr::semi_join(
        extractions,
        dplyr::bind_rows(association_snps, study_extractions_snps),
        by = c("study_name", "snp" = "candidate_snp")
      )
      associations <- dplyr::bind_rows(
        dplyr::mutate(extractions, general = TRUE),
        dplyr::mutate(specific_extractions, general = FALSE)
      )

      associations <- variant_annotations_subset[associations, on = "snp"]
      associations <- studies_subset[associations, on = c("study_name" = "study_name")]
      associations <- associations[,
        .(variant_id, study_id, BETA = beta, SE = se, imputed, p, EAF = eaf, flipped, general)
      ]

      message(
        "Extracted ", nrow(associations[general == TRUE]),
        " general associations and ",
        nrow(associations[general == FALSE]),
        " specific associations for ", ld_block
      )
      return(associations)
    },
    error = function(e) {
      message("Error processing ld_block: ", ld_block, " - ", e)
      return(NULL)
    }
  ))
}


get_table_column_names <- function(table) {
  message("Populated ", table$name)
  lines <- unlist(strsplit(table$query, "\n")) |> trimws()
  table_column_names <- sub("^([A-Za-z0-9_]+).*", "\\1", lines)
  table_column_names <- table_column_names[
    table_column_names != "CREATE" &
      table_column_names != "FOREIGN" &
      table_column_names != "PRIMARY" &
      table_column_names != "REFERENCES" &
      table_column_names != "" &
      table_column_names != "(" &
      table_column_names != ")"
  ]

  return(table_column_names)
}

load_pathway_tables <- function(studies_db) {
  gene_lookup <- data.table::as.data.table(studies_db$gene_annotations$data)[
    , .(ensembl_id, gene_id = id)
  ]

  all_mappings <- data.table::data.table()

  kegg_file <- file.path(variant_annotation_dir, "kegg_pathways_output.txt")
  if (file.exists(kegg_file)) {
    kegg <- data.table::fread(kegg_file, showProgress = FALSE)
    data.table::setnames(kegg, "gene_id", "ensembl_id")
    kegg <- gene_lookup[kegg, on = "ensembl_id", nomatch = NULL]
    kegg <- kegg[, .(gene_id, term_id, source, description)]
    all_mappings <- data.table::rbindlist(list(all_mappings, kegg))
    message("Loaded ", nrow(kegg), " KEGG pathway mappings")
  } else {
    message("KEGG file not found: ", kegg_file)
  }

  string_file <- file.path(variant_annotation_dir, "9606.protein.enrichment.terms.v12.0.txt.gz")
  ensp_file <- file.path(variant_annotation_dir, "ensg_to_ensp_mapping.tsv")
  if (file.exists(string_file) && file.exists(ensp_file)) {
    ensp_mapping <- data.table::fread(ensp_file, showProgress = FALSE)

    string_terms <- data.table::fread(string_file, showProgress = FALSE)
    data.table::setnames(string_terms, "#string_protein_id", "string_protein_id")

    string_terms <- string_terms[grepl("^Reactome|^Human Phenotype", category)]

    string_terms[grepl("Reactome", category), source := "Reactome"]
    string_terms[grepl("Human Phenotype", category), source := "HP"]

    string_terms[, ensp_id := sub("^9606\\.", "", string_protein_id)]

    string_terms <- ensp_mapping[string_terms, on = "ensp_id", nomatch = NULL]
    data.table::setnames(string_terms, "ensg_id", "ensembl_id")
    string_terms <- gene_lookup[string_terms, on = "ensembl_id", nomatch = NULL]
    string_terms <- string_terms[, .(gene_id, term_id = term, source, description)]

    all_mappings <- data.table::rbindlist(list(all_mappings, string_terms))
    message("Loaded ", nrow(string_terms), " STRING enrichment term mappings (Reactome + HP)")
  } else {
    message("STRING/ENSP files not found, skipping Reactome + HP terms")
  }

  all_mappings <- unique(all_mappings, by = c("gene_id", "term_id"))
  studies_db$pathway_mappings$data <- all_mappings

  if (nrow(all_mappings) == 0) {
    message("No pathway data found")
    studies_db$pathway_sizes$data <- data.table::data.table(
      term_id = character(), source = character(), description = character(),
      pathway_size = integer(), background_size = integer()
    )
    return(studies_db)
  }

  pathway_sizes <- all_mappings[
    , .(pathway_size = data.table::uniqueN(gene_id)),
    by = .(term_id, source, description)
  ]
  background_sizes <- all_mappings[
    , .(background_size = data.table::uniqueN(gene_id)),
    by = source
  ]
  pathway_sizes <- background_sizes[pathway_sizes, on = "source"]
  data.table::setcolorder(
    pathway_sizes,
    c("term_id", "source", "description", "pathway_size", "background_size")
  )
  studies_db$pathway_sizes$data <- pathway_sizes

  message(
    "Pathway tables: ", nrow(all_mappings), " gene-pathway mappings across ",
    nrow(pathway_sizes), " pathways (",
    paste(unique(all_mappings$source), collapse = ", "), ")"
  )

  return(studies_db)
}

invisible(main())
