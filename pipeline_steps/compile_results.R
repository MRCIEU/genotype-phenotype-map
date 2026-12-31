source("constants.R")

parser <- argparser::arg_parser("Compile results from pipeline")
# INPUT
parser <- argparser::add_argument(
  parser,
  "--studies_to_process",
  help = "Studies to process",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--studies_processed",
  help = "Current state of processed studies",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--traits_processed",
  help = "Current state of processed traits",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--block_list",
  help = "CSV of study id patterns to exclude from compiled output (columns: id_pattern, cis_trans)",
  type = "character",
  default = NA
)
parser <- argparser::add_argument(
  parser,
  "--allow_list",
  help = paste(
    "CSV of study id patterns (columns: id_pattern, cis_trans) to cut a release to: the allowed studies,",
    "plus the studies and LD blocks they colocalise with"
  ),
  type = "character",
  default = NA
)
# OUTPUT
parser <- argparser::add_argument(
  parser,
  "--new_studies_processed_file",
  help = "New studies processed file to save",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--new_traits_processed_file",
  help = "New traits processed file to save",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--study_extractions_file",
  help = "Compiled result file to save",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--coloc_pairwise_results_file",
  help = "Compiled result file to save",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--coloc_clustered_results_file",
  help = "Compiled result file to save",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--rare_results_file",
  help = "Compiled result file to save",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--compiled_results_metadata_file",
  help = "Compiled result metadata file to save",
  type = "character"
)

args <- argparser::parse_args(parser)

block_list <- NULL
block_list_path <- args$block_list
if (!is.na(block_list_path) && file.exists(block_list_path)) {
  block_list_path <- normalizePath(block_list_path)
  block_list <- vroom::vroom(block_list_path, show_col_types = F)
}

allow_list <- NULL
if (!is.na(args$allow_list)) {
  if (!file.exists(args$allow_list)) stop(glue::glue("Error: allow list not found: {args$allow_list}"))
  allow_list <- vroom::vroom(args$allow_list, show_col_types = F)
}

main <- function() {
  ld_blocks_file <- if (!is.na(TEST_RUN)) "../tests/data/ld_blocks.tsv" else "data/ld_blocks.tsv"
  ld_blocks <- vroom::vroom(ld_blocks_file, show_col_types = F)
  ld_info <- construct_ld_block(ld_blocks$ancestry, ld_blocks$chr, ld_blocks$start, ld_blocks$stop) |>
    dplyr::filter(dir.exists(ld_block_data))

  message("Aggregating data produced by pipeline")
  pipeline_data <- aggregate_data_produced_by_pipeline(
    ld_info,
    args$studies_to_process,
    args$studies_processed,
    args$traits_processed
  )

  message("Creating study extractions")
  pipeline_data$study_extractions <- create_study_extractions(pipeline_data)

  message("Writing results")
  vroom::vroom_write(pipeline_data$studies_processed, args$new_studies_processed_file)
  vroom::vroom_write(pipeline_data$traits_processed, args$new_traits_processed_file)
  vroom::vroom_write(pipeline_data$study_extractions, args$study_extractions_file)
  vroom::vroom_write(pipeline_data$rare_results, args$rare_results_file)
  vroom::vroom_write(pipeline_data$coloc_clustered_results, args$coloc_clustered_results_file)
  # The parts are already gzipped, and gzip files joined end to end are one valid gzip file
  file.create(args$coloc_pairwise_results_file)
  joined <- file.append(args$coloc_pairwise_results_file, pipeline_data$coloc_pairwise_parts)
  if (!all(joined)) {
    # an error still exits with status 0, so a half written file would look finished to snakemake
    file.remove(args$coloc_pairwise_results_file)
    stop("Error: could not join all of the coloc_pairwise parts")
  }
  return()
}

aggregate_data_produced_by_pipeline <- function(
  ld_info,
  studies_to_process_file,
  studies_processed_file,
  traits_processed_file
) {
  file_names <- ld_block_file_basenames(block_list_path)

  message("Aggregating extracted_studies")
  extracted_studies_files <- Filter(
    function(file) file.exists(file),
    file.path(ld_info$ld_block_data, file_names$extracted_studies)
  )
  message(glue::glue("Reading {length(extracted_studies_files)} extracted_studies file(s)"))
  extracted_studies <- lapply(extracted_studies_files, function(file) {
    return(vroom::vroom(file, show_col_types = F))
  }) |> dplyr::bind_rows()

  # Extractions are blocked per study and LD block, using the cis_trans of the extraction, as the
  # pairwise, clustered and rare results have no cis_trans column
  blocked_keys <- character(0)
  if (!is.null(block_list) && nrow(block_list) > 0) {
    blocked_extractions <- extracted_studies |>
      dplyr::filter(is_study_blocked(block_list, study, cis_trans)) |>
      dplyr::distinct(study, ld_block)
    blocked_keys <- paste(blocked_extractions$study, blocked_extractions$ld_block)
    message(glue::glue("Blocking {nrow(blocked_extractions)} study extraction(s) from {block_list_path}"))
  }

  allowed_studies <- NULL
  if (!is.null(allow_list) && nrow(allow_list) > 0) {
    unblocked_extractions <- extracted_studies |> dplyr::filter(!paste(study, ld_block) %in% blocked_keys)
    all_studies <- unique(unblocked_extractions$study)
    allowed_studies <- all_studies[is_study_blocked(allow_list, all_studies, rep(NA_character_, length(all_studies)))]
    message(glue::glue("Allowing {length(allowed_studies)} studies from {args$allow_list}"))
  }

  message("Aggregating coloc_pairwise")
  pairwise_coloc_input_files <- Filter(
    function(file) file.exists(file),
    file.path(ld_info$ld_block_data, file_names$coloc_pairwise)
  )
  message(glue::glue("Reading {length(pairwise_coloc_input_files)} coloc_pairwise file(s)"))
  # Each fork filters one LD block and writes it as a gzipped part, which main() joins together: passing ~1.2B rows
  # back to this process took over an hour and ~400GB of RAM. This is before the other tables are read, so that the
  # forks stay small.
  # Keep weakly informative pairs only (H3 or H4 above a low floor); full pairs remain in per-block files.
  coloc_pairwise_compile_pp_threshold <- 0.2
  coloc_pairwise_parts <- file.path(
    tempdir(), glue::glue("coloc_pairwise_part_{seq_along(pairwise_coloc_input_files)}.tsv.gz")
  )
  coloc_pairwise_blocks <- parallel::mclapply(
    seq_along(pairwise_coloc_input_files),
    mc.cores = 32,
    mc.preschedule = FALSE,
    function(i) {
      data.table::setDTthreads(1)
      pairs <- data.table::fread(pairwise_coloc_input_files[i], showProgress = FALSE)
      pairs <- pairs[
        PP.H4.abf > coloc_pairwise_compile_pp_threshold |
          PP.H3.abf > coloc_pairwise_compile_pp_threshold
      ]
      if (length(blocked_keys) > 0) {
        pairs <- pairs[
          !paste(study_a, ld_block) %in% blocked_keys &
            !paste(study_b, ld_block) %in% blocked_keys
        ]
      }
      released_keys <- NULL
      if (!is.null(allowed_studies)) {
        pairs <- pairs[study_a %in% allowed_studies | study_b %in% allowed_studies]
        released_keys <- unique(pairs[, list(study = c(study_a, study_b), ld_block = c(ld_block, ld_block))])
      }
      # fwrite makes an invalid gzip file out of 0 rows, so an LD block without any pairs has no part
      if (nrow(pairs) > 0) {
        data.table::fwrite(pairs, coloc_pairwise_parts[i], sep = "\t", na = "NA", col.names = FALSE)
      }
      return(list(rows = nrow(pairs), header = pairs[0], released_keys = released_keys))
    }
  )

  # mclapply only warns about a failed fork, which would leave its LD block out of the release
  failed_blocks <- !vapply(coloc_pairwise_blocks, is.list, logical(1))
  if (any(failed_blocks)) {
    failures <- paste(pairwise_coloc_input_files[failed_blocks], as.character(coloc_pairwise_blocks[failed_blocks]))
    stop("Error: could not compile coloc_pairwise file(s):\n", paste(failures, collapse = "\n"))
  }
  if (length(unique(lapply(coloc_pairwise_blocks, function(block) names(block$header)))) > 1) {
    stop("Error: the coloc_pairwise files do not all have the same columns")
  }

  coloc_pairwise_rows <- vapply(coloc_pairwise_blocks, function(block) block$rows, numeric(1))
  coloc_pairwise_header <- if (length(coloc_pairwise_blocks) > 0) coloc_pairwise_blocks[[1]]$header else data.frame()
  coloc_pairwise_header_file <- file.path(tempdir(), "coloc_pairwise_header.tsv.gz")
  vroom::vroom_write(coloc_pairwise_header, coloc_pairwise_header_file)
  coloc_pairwise_parts <- c(coloc_pairwise_header_file, coloc_pairwise_parts[coloc_pairwise_rows > 0])
  message(glue::glue(
    "pairwise coloc results: {sum(coloc_pairwise_rows)} ",
    "(kept PP.H3 or PP.H4 > {coloc_pairwise_compile_pp_threshold} per LD block)"
  ))

  message("Aggregating standardised_studies")
  standardised_studies_files <- Filter(
    function(file) file.exists(file),
    file.path(ld_info$ld_block_data, file_names$standardised_studies)
  )
  message(glue::glue("Reading {length(standardised_studies_files)} standardised_studies file(s)"))
  standardised_studies <- lapply(standardised_studies_files, function(file) {
    return(vroom::vroom(file, show_col_types = F, col_types = standardised_column_types))
  }) |> dplyr::bind_rows()

  message("Aggregating imputed_studies")
  imputed_studies_files <- Filter(
    function(file) file.exists(file),
    file.path(ld_info$ld_block_data, file_names$imputed_studies)
  )
  message(glue::glue("Reading {length(imputed_studies_files)} imputed_studies file(s)"))
  imputed_studies <- lapply(imputed_studies_files, function(file) {
    return(vroom::vroom(file, show_col_types = F, col_types = imputed_column_types))
  }) |> dplyr::bind_rows()

  message("Aggregating finemapped_studies")
  finemapped_studies_files <- Filter(
    function(file) file.exists(file),
    file.path(ld_info$ld_block_data, file_names$finemapped_studies)
  )
  message(glue::glue("Reading {length(finemapped_studies_files)} finemapped_studies file(s)"))
  finemapped_studies <- lapply(finemapped_studies_files, function(file) {
    return(vroom::vroom(file, show_col_types = F, col_types = finemapped_column_types))
  }) |> dplyr::bind_rows()

  message("Aggregating coloc_clustered")
  coloc_clustered_input_files <- Filter(
    function(file) file.exists(file),
    file.path(ld_info$ld_block_data, file_names$clustered)
  )
  coloc_clustered_results <- vroom_multi(
    coloc_clustered_input_files,
    "coloc_clustered",
    delim = "\t",
    show_col_types = F
  )
  message("clustered coloc results: ", nrow(coloc_clustered_results))

  coloc_clustered_results <- coloc_clustered_results |>
    dplyr::group_by(ld_block, component) |>
    dplyr::mutate(coloc_group_id = dplyr::cur_group_id()) |>
    dplyr::ungroup() |>
    dplyr::arrange(coloc_group_id)

  message("Aggregating compare_rare_results")
  compare_rare_input_files <- Filter(
    function(file) file.exists(file),
    file.path(ld_info$ld_block_data, file_names$compare_rare_results)
  )
  if (length(compare_rare_input_files) == 0) {
    message("Reading 0 compare_rare_results file(s)")
    compare_rare_results <- data.frame()
  } else {
    compare_rare_results <- vroom_multi(
      compare_rare_input_files,
      "compare_rare_results",
      delim = "\t",
      show_col_types = F
    )
  }

  studies_to_process <- vroom::vroom(
    studies_to_process_file,
    show_col_types = F,
    col_types = studies_processed_column_types
  )

  studies_with_extractions <- character(0)
  if (nrow(extracted_studies) > 0) {
    studies_with_extractions <- unique(extracted_studies$study)
  }
  studies_to_add <- studies_to_process |>
    dplyr::filter(study_name %in% studies_with_extractions)
  message(glue::glue(
    "Adding {nrow(studies_to_add)} of {nrow(studies_to_process)} studies to studies_processed ",
    "(studies with LD block extractions only)"
  ))

  if (file.exists(studies_processed_file)) {
    studies_processed <- vroom::vroom(
      studies_processed_file,
      show_col_types = F,
      col_types = studies_processed_column_types
    )
    # Newer metadata is appended last; keep the last row per study_name so
    # non-identical historical duplicates do not accumulate.
    studies_processed <- dplyr::bind_rows(studies_processed, studies_to_add)
    studies_processed <- studies_processed[!duplicated(studies_processed$study_name, fromLast = TRUE), ]
  } else {
    studies_processed <- studies_to_add[!duplicated(studies_to_add$study_name, fromLast = TRUE), ]
  }

  if (file.exists(traits_processed_file)) {
    traits_processed <- vroom::vroom(traits_processed_file, show_col_types = F)
  } else {
    traits_processed <- data.frame(data_type = c(), study_name = c(), trait = c())
  }

  # A trait row is made only by the study that owns it (study_name == trait), so {name}-rare shares {name}'s
  # trait. The owner comes from studies_to_process when only another study of its trait has extractions
  traits_unprocessed <- dplyr::bind_rows(studies_processed, studies_to_process) |>
    dplyr::filter(study_name == trait & trait %in% studies_processed$trait) |>
    dplyr::filter(!study_name %in% traits_processed$study_name) |>
    dplyr::distinct(study_name, .keep_all = TRUE) |>
    dplyr::select(data_type, study_name, trait_name) |>
    dplyr::rename(trait = trait_name)

  traits_processed <- dplyr::bind_rows(traits_processed, traits_unprocessed) |> dplyr::distinct()
  if (!"category" %in% colnames(traits_processed)) {
    traits_processed <- dplyr::mutate(traits_processed, category = NA)
  }

  if (!is.null(block_list) && nrow(block_list) > 0) {
    extracted_studies <- extracted_studies |> dplyr::filter(!paste(study, ld_block) %in% blocked_keys)
    standardised_studies <- standardised_studies |> dplyr::filter(!paste(study, ld_block) %in% blocked_keys)
    imputed_studies <- imputed_studies |> dplyr::filter(!paste(study, ld_block) %in% blocked_keys)
    finemapped_studies <- finemapped_studies |> dplyr::filter(!paste(study, ld_block) %in% blocked_keys)

    # Whole studies are only removed by block list rows without a cis_trans
    studies_processed <- studies_processed |>
      dplyr::filter(!is_study_blocked(block_list, study_name, rep(NA_character_, dplyr::n())))
    # A blocked study's trait stays while a kept study (e.g. its rare exome partner) still uses it
    traits_processed <- traits_processed |>
      dplyr::filter(
        !is_study_blocked(block_list, study_name, rep(NA_character_, dplyr::n())) |
          study_name %in% studies_processed$trait
      )

    coloc_clustered_results <- coloc_clustered_results |>
      dplyr::filter(!paste(sub("_.*", "", unique_study_id), ld_block) %in% blocked_keys)

    if (nrow(compare_rare_results) > 0 && "traits" %in% names(compare_rare_results)) {
      # One lookup for every trait of every row: %in% per row hashes all of the (millions of) blocked keys each time
      rare_traits <- strsplit(compare_rare_results$traits, ", ")
      rare_rows <- rep(seq_along(rare_traits), lengths(rare_traits))
      rare_studies <- sub("_.*", "", trimws(unlist(rare_traits)))
      blocked_rows <- rare_rows[paste(rare_studies, compare_rare_results$ld_block[rare_rows]) %in% blocked_keys]
      compare_rare_results <- compare_rare_results |>
        dplyr::filter(!dplyr::row_number() %in% blocked_rows)
    }
  }

  if (!is.null(allowed_studies)) {
    # A side release keeps the allowed studies, plus the studies and LD blocks they colocalise with
    coloc_clustered_results <- coloc_clustered_results |>
      dplyr::group_by(ld_block, component) |>
      dplyr::filter(any(sub("_.*", "", unique_study_id) %in% allowed_studies)) |>
      dplyr::ungroup()

    rare_keys <- data.frame(study = character(), ld_block = character())
    if (nrow(compare_rare_results) > 0 && "traits" %in% names(compare_rare_results)) {
      compare_rare_results <- compare_rare_results |>
        dplyr::filter(vapply(strsplit(traits, ", "), function(ids) {
          return(any(sub("_.*", "", trimws(ids)) %in% allowed_studies))
        }, logical(1)))
      rare_keys <- compare_rare_results |>
        dplyr::select(traits, ld_block) |>
        tidyr::separate_rows(traits, sep = ", ") |>
        dplyr::transmute(study = sub("_.*", "", trimws(traits)), ld_block)
    }

    released_keys <- dplyr::bind_rows(
      extracted_studies |> dplyr::filter(study %in% allowed_studies) |> dplyr::select(study, ld_block),
      lapply(coloc_pairwise_blocks, function(block) block$released_keys) |> dplyr::bind_rows(),
      coloc_clustered_results |> dplyr::transmute(study = sub("_.*", "", unique_study_id), ld_block),
      rare_keys
    ) |>
      dplyr::distinct()
    released_key_strings <- paste(released_keys$study, released_keys$ld_block)
    message(glue::glue("Releasing {nrow(released_keys)} study extraction(s)"))

    extracted_studies <- extracted_studies |> dplyr::filter(paste(study, ld_block) %in% released_key_strings)
    standardised_studies <- standardised_studies |> dplyr::filter(paste(study, ld_block) %in% released_key_strings)
    imputed_studies <- imputed_studies |> dplyr::filter(paste(study, ld_block) %in% released_key_strings)
    finemapped_studies <- finemapped_studies |> dplyr::filter(paste(study, ld_block) %in% released_key_strings)

    studies_processed <- studies_processed |> dplyr::filter(study_name %in% released_keys$study)
    traits_processed <- traits_processed |>
      dplyr::filter(study_name %in% c(released_keys$study, studies_processed$trait))
  }

  return(list(
    extracted_studies = extracted_studies,
    standardised_studies = standardised_studies,
    imputed_studies = imputed_studies,
    finemapped_studies = finemapped_studies,
    coloc_pairwise_parts = coloc_pairwise_parts,
    coloc_clustered_results = coloc_clustered_results,
    rare_results = compare_rare_results,
    studies_processed = studies_processed,
    traits_processed = traits_processed
  ))
}

create_study_extractions <- function(pipeline_data) {
  finemapped_studies <- pipeline_data$finemapped_studies |>
    dplyr::filter(min_p <= p_value_threshold) |>
    dplyr::mutate(
      file = sub("//", "/", file),
      svg_file = sub("//", "/", svg_file),
      file_with_lbfs = sub("//", "/", file_with_lbfs),
      credible_set = as.numeric(sub(".*_", "", unique_study_id))
    ) |>
    dplyr::select(
      study, unique_study_id, file, snp, chr, bp, min_p,
      cis_trans, ld_block, svg_file, file_with_lbfs, ignore, credible_set
    )

  finemapped_studies$known_gene <- pipeline_data$studies_processed$gene[
    match(finemapped_studies$study, pipeline_data$studies_processed$study_name)
  ]

  study_data_types <- pipeline_data$studies_processed |>
    dplyr::select(study_name, data_type, gene)

  finemapped_studies <- finemapped_studies |>
    dplyr::left_join(study_data_types, by = c("study" = "study_name")) |>
    dplyr::mutate(
      situated_gene = dplyr::if_else(data_type == data_types$methylation, gene, NA_character_),
      known_gene = dplyr::if_else(data_type == data_types$methylation, NA_character_, known_gene)
    ) |>
    dplyr::select(-data_type, -gene)

  rare_genes_study_map <- pipeline_data$studies_processed |>
    dplyr::filter(variant_type != variant_types$common & !is.na(gene)) |>
    dplyr::select(study_name, gene) |>
    dplyr::rename(known_gene = gene)

  if (nrow(pipeline_data$rare_results) > 0) {
    rare_studies <- pipeline_data$rare_results |>
      dplyr::mutate(candidate_snp = trimws(candidate_snp), credible_set = NA) |>
      tidyr::separate_rows(traits, min_ps, genes, files, sep = ", ") |>
      dplyr::rename(
        unique_study_id = traits, min_p = min_ps,
        situated_gene = genes, file = files, snp = candidate_snp
      ) |>
      dplyr::mutate(min_p = as.numeric(min_p)) |>
      tidyr::separate(unique_study_id, into = c("study", "ancestry", "chr", "bp"), sep = "_", remove = F) |>
      dplyr::mutate(bp = as.numeric(sub("-.*", "", bp))) |>
      dplyr::mutate(file_with_lbfs = NA, svg_file = NA, ignore = F) |>
      dplyr::mutate(
        known_gene = rare_genes_study_map$known_gene[match(study, rare_genes_study_map$study_name)],
        cis_trans = dplyr::case_when(
          is.na(known_gene) | is.na(situated_gene) ~ NA_character_,
          known_gene == situated_gene ~ "cis",
          TRUE ~ "trans"
        )
      ) |>
      dplyr::select(
        study, unique_study_id, file, snp, chr, bp, min_p,
        cis_trans, ld_block, file_with_lbfs, svg_file, ignore, credible_set,
        known_gene, situated_gene
      )
  } else {
    rare_studies <- data.frame()
  }

  all_studies <- dplyr::bind_rows(finemapped_studies, rare_studies)
  return(all_studies)
}

invisible(main())
