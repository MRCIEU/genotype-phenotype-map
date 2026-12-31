# Non-interactive scripts must exit non-zero on error, otherwise Rscript exits 0 and snakemake carries on
options(error = function() {
  traceback(20)
  if (!interactive()) quit(save = "no", status = 1)
})
Sys.setenv("VROOM_CONNECTION_SIZE" = 500000)
options(duckdb.shared_home = TRUE)

data_dir <- Sys.getenv("DATA_DIR")
gwas_upload_dir <- Sys.getenv("DATA_DIR")
results_dir <- Sys.getenv("RESULTS_DIR")
oracle_api_server <- Sys.getenv("ORACLE_SERVER")
oracle_upload_server <- Sys.getenv("ORACLE_UPLOAD_SERVER")
TEST_RUN <- Sys.getenv("TEST_RUN", NA)
is_test_run <- !is.na(TEST_RUN)

min_p_allowed_for_worker <- 1e-6
genome_wide_p_value_threshold <- 5e-8
lowest_p_value_threshold <- 1.5e-4

minimum_extraction_size_for_dense_coverage <- 150
minimum_extraction_size_for_sparse_coverage <- 4

posterior_prob_h4_threshold <- 0.8
posterior_prob_threshold_minimum <- 0.5

gpm_website_data <- list(
  url = "https://gpmap.opengwas.io",
  contact = "https://gpmap.opengwas.io/contact",
  name = "The Genotype-Phenotype Map Team"
)

latest_results_dir <- glue::glue("{results_dir}latest/")
current_results_dir <- glue::glue("{results_dir}current/")
results_analysis_dir <- glue::glue("{latest_results_dir}analysis/")
pipeline_metadata_dir <- glue::glue("{data_dir}pipeline_metadata/")
ld_block_data_dir <- glue::glue("{data_dir}ld_blocks/")
ld_reference_panel_dir <- glue::glue("{data_dir}ld_reference_panel_hg38/")
liftover_dir <- glue::glue("{data_dir}liftover/")
extracted_study_dir <- glue::glue("{data_dir}study/")
variant_annotation_dir <- glue::glue("{data_dir}variant_annotation/")
ti_pairs_data_dir <- Sys.getenv("TI_PAIRS_DATA_DIR", glue::glue("{data_dir}ti_pairs/"))
static_web_dir <- glue::glue("{current_results_dir}static_web/")
svg_dir <- glue::glue("{static_web_dir}svgs/")
trait_cleaning_dir <- glue::glue("{data_dir}trait_cleaning/")
trait_deduplication_file <- glue::glue("{trait_cleaning_dir}common_phenotypic_trait_deduplication.tsv")

oracle_bucket_name <- Sys.getenv("ORACLE_BUCKET_NAME")
oracle_public_bucket_name <- Sys.getenv("ORACLE_PUBLIC_BUCKET_NAME", "gp_map_public")
server_sync_dir <- file.path(data_dir, "rsync_to_server")
oracle_data_dir <- "/oradiskvdb1/data/"

bespoke_parsing_options <- list(
  none = "none",
  gtex_sqtl = "gtex_sqtl",
  interval_sqtl = "interval_sqtl",
  methqtl = "methqtl"
)

data_types <- list(
  splice_variant = "splice_variant",
  transcript = "transcript",
  gene_expression = "gene_expression",
  protein = "protein",
  methylation = "methylation",
  metabolome = "metabolome",
  cell_trait = "cell_trait",
  plasma_protein = "plasma_protein",
  phenotype = "phenotype"
)

non_qtl_data_types <- c(
  data_types$metabolome,
  data_types$cell_trait,
  data_types$plasma_protein,
  data_types$phenotype
)
qtl_data_types <- c(
  data_types$splice_variant,
  data_types$transcript,
  data_types$gene_expression,
  data_types$protein,
  data_types$methylation
)

data_type_names <- list(
  splice_variant = "sQTL",
  transcript = "tQTL",
  gene_expression = "eQTL",
  protein = "pQTL",
  methylation = "methQTL",
  metabolome = "metaQTL",
  cell_trait = "Cell Trait",
  plasma_protein = "Targeted Protein Measure",
  phenotype = "Phenotype"
)
cell_types <- c(
  "B Atypical",
  "B IN",
  "B Mem",
  "B Naive",
  "CD4 CTL 1",
  "CD4 CTL 2",
  "CD4 ET",
  "CD4 NC",
  "CD4 SOX4",
  "CD4 STIM",
  "CD4 TCM",
  "CD4 TFH",
  "CD4 THIFNR",
  "CD4 Treg",
  "CD4 TRM ITGAE hi",
  "CD4 TRM ITGAE lo",
  "CD8 ET",
  "CD8 GZMK",
  "CD8 IFNR",
  "CD8 KIR",
  "CD8 MAIT",
  "CD8 NC",
  "CD8 S100B",
  "CD8 STIM",
  "CD8 TCM",
  "CD8 TEM",
  "CD8 TRM",
  "cDC1",
  "cDC2",
  "DC",
  "DC3",
  "Macrophages",
  "Mono C",
  "Mono CD14",
  "Mono CD16",
  "Mono NC",
  "mregDC",
  "NK",
  "NK CD16 neg",
  "NK CD16 pos",
  "NKR",
  "pDC",
  "Plasma",
  "TFH",
  "TH1",
  "TH2",
  "TH17",
  "THSTAR",
  "Treg Mem",
  "Treg Naive"
)
study_categories <- list(continuous = "continuous", categorical = "categorical")
data_formats <- list(
  opengwas = "opengwas", besd = "besd", tsv = "tsv", summary_stats = "summary_stats", ogquery = "ogquery"
)
cis_trans <- list(cis_only = "cis", trans_only = "trans", cis_trans = "cis_trans")
variant_types <- list(common = "common", rare_exome = "rare_exome", rare_wgs = "rare_wgs")
ancestry_map <- list(EUR = "European", EAS = "East Asian", AFR = "African", SAS = "South Asian")
reverse_ancestry_map <- setNames(names(ancestry_map), ancestry_map)

reference_builds <- list(GRCh37 = "GRCh37", GRCh38 = "GRCh38")
available_liftover_conversions <- list(
  "GRCh36GRCh37" = glue::glue("{liftover_dir}hg18ToHg19.over.chain.gz"),
  "GRCh38GRCh37" = glue::glue("{liftover_dir}hg38ToHg19.over.chain.gz"),
  "GRCh37GRCh38" = glue::glue("{liftover_dir}/hg19ToHg38.over.chain.gz")
)
extraction_file_types <- list(vcf = "vcf", csv = "csv")
coverage_types <- list(dense = "dense", sparse = "sparse")
metadata_types <- list(json = "json", tsv = "tsv", csv = "csv")

# ogquery reads OpenGWAS Store Releases, in the image's Python venv; these are the store formats it is known to read
ogquery_python <- "/opt/venv/bin/python"
ogquery_format_versions <- c("0.3.0", "0.4.0")

# Standardised GWAS column names that can be remapped in summary_stats metadata.csv
summary_stats_column_map_fields <- c(
  "SNP", "RSID", "CHR", "BP", "EA", "OA", "P", "BETA", "OR", "SE", "EAF", "N"
)

standardised_gwas_columns <- c("CHR", "BP", "EA", "OA", "EAF", "BETA", "SE", "P", "SNP", "Z", "GENE")
required_columns <- c("CHR", "BP", "EA", "OA", "EAF", "BETA", "SE", "P")
beta_columns <- c("BETA", "SE")
or_columns <- c("OR", "OR_LB", "OR_UB")

standardised_column_types <- vroom::cols(
  chr = vroom::col_character(),
  bp = vroom::col_number(),
  sample_size = vroom::col_number(),
  p_value_threshold = vroom::col_number(),
  snps_removed_by_reference_panel = vroom::col_number(),
  eaf_from_reference_panel = vroom::col_logical(),
  time_taken = vroom::col_character()
)

imputed_column_types <- vroom::cols(
  chr = vroom::col_character(),
  bp = vroom::col_number(),
  sample_size = vroom::col_number(),
  p_value_threshold = vroom::col_number(),
  rows_imputed = vroom::col_number(),
  b_cor = vroom::col_number(),
  se_cor = vroom::col_number(),
  z_adj = vroom::col_number(),
  se_adj = vroom::col_number(),
  significant_rows_imputed = vroom::col_number(),
  significant_rows_filtered = vroom::col_number(),
  time_taken = vroom::col_character()
)

finemapped_column_types <- vroom::cols(
  chr = vroom::col_character(),
  bp = vroom::col_number(),
  min_p = vroom::col_number(),
  sample_size = vroom::col_number(),
  p_value_threshold = vroom::col_number(),
  first_finemap_num_results = vroom::col_number(),
  second_finemap_num_results = vroom::col_number(),
  qc_step_run = vroom::col_logical(),
  snps_removed_by_qc = vroom::col_number(),
  time_taken = vroom::col_character(),
  cis_trans = vroom::col_character(),
  ignore = vroom::col_logical(),
  file = vroom::col_character(),
  svg_file = vroom::col_character(),
  file_with_lbfs = vroom::col_character(),
  coverage = vroom::col_character()
)

studies_processed_column_types <- vroom::cols(
  data_type = vroom::col_character(),
  data_format = vroom::col_character(),
  study_name = vroom::col_character(),
  trait = vroom::col_character(),
  ancestry = vroom::col_character(),
  sample_size = vroom::col_number(),
  category = vroom::col_character(),
  study_location = vroom::col_character(),
  extracted_location = vroom::col_character(),
  reference_build = vroom::col_character(),
  p_value_threshold = vroom::col_number(),
  gene = vroom::col_character(),
  probe = vroom::col_character(),
  tissue = vroom::col_character(),
  source = vroom::col_character(),
  variant_type = vroom::col_character(),
  trait_name = vroom::col_character(),
  ensg = vroom::col_character(),
  coverage = vroom::col_character(),
  heritability = vroom::col_double(),
  heritability_se = vroom::col_double()
)

coloc_clustered_results_column_types <- vroom::cols(
  unique_study_id = vroom::col_character(),
  component = vroom::col_number(),
  ld_block = vroom::col_character(),
  snp = vroom::col_character(),
  h4_connectedness = vroom::col_double(),
  h3_connectedness = vroom::col_double()
)

coloc_pairwise_results_column_types <- vroom::cols(
  unique_study_a = vroom::col_character(),
  study_a = vroom::col_character(),
  unique_study_b = vroom::col_character(),
  study_b = vroom::col_character(),
  bp_distance = vroom::col_double(),
  ignore = vroom::col_logical(),
  nsnps = vroom::col_number(),
  hit1 = vroom::col_character(),
  hit2 = vroom::col_character(),
  PP.H0.abf = vroom::col_double(),
  PP.H1.abf = vroom::col_double(),
  PP.H2.abf = vroom::col_double(),
  PP.H3.abf = vroom::col_double(),
  PP.H4.abf = vroom::col_double(),
  idx1 = vroom::col_number(),
  idx2 = vroom::col_number(),
  h4 = vroom::col_double(),
  ld_block = vroom::col_character(),
  false_positive = vroom::col_logical(),
  false_negative = vroom::col_logical()
)

# Read multiple files with vroom; on column-mismatch errors, print per-file ncol.
vroom_multi <- function(files, label, ...) {
  message(glue::glue("Reading {length(files)} {label} file(s)"))
  if (length(files) == 0) {
    return(NULL)
  }
  return(tryCatch(
    vroom::vroom(files, ...),
    error = function(e) {
      message(glue::glue("Failed while reading {label}: {conditionMessage(e)}"))
      for (f in files) {
        nc <- tryCatch(
          ncol(vroom::vroom(f, n_max = 0, show_col_types = FALSE)),
          error = function(...) NA_integer_
        )
        message(glue::glue("  {nc} cols: {f}"))
      }
      stop(e)
    }
  ))
}

file_prefix <- function(file_path) {
  file_name <- basename(file_path)
  file_prefix <- sub("\\..*", "", file_name)
  return(file_prefix)
}

ld_block_dirs <- function(block) {
  ld_info <- data.frame(
    block = block,
    ld_block_data = glue::glue("{ld_block_data_dir}{block}"),
    ld_reference_panel_prefix = glue::glue("{ld_reference_panel_dir}{block}")
  )
  # ld_info <- dplyr::bind_cols(ld_info, ld_block_components(block))
  return(ld_info)
}

# Basenames for files stored under an LD-block data directory.
# Optional block_list adds a suffix to clustered/igraph outputs only.
ld_block_file_basenames <- function(block_list = NA) {
  block_list_name <- get_block_list_name(block_list)
  block_list_suffix <- if (is.null(block_list_name)) "" else glue::glue("_{block_list_name}")

  return(list(
    extracted_studies = "extracted_studies.tsv",
    standardised_studies = "standardised_studies.tsv",
    standardised_skipped = "standardised_skipped.tsv",
    imputed_studies = "imputed_studies.tsv",
    finemapped_studies = "finemapped_studies.tsv",
    coloc_pairwise = "coloc_pairwise_results.tsv.gz",
    clustered = glue::glue("clustered_results{block_list_suffix}.tsv.gz"),
    igraph_clustered = glue::glue("igraph_clustered_results{block_list_suffix}.rds"),
    compare_rare_results = "compare_rare_results.tsv",
    compare_rare_cached = "compare_rare_cached_studies.tsv",
    rare_significant_variants = "rare_significant_variants.tsv.gz",
    standardisation_complete = "standardisation_complete",
    imputation_complete = "imputation_complete",
    finemapping_complete = "finemapping_complete",
    coloc_complete = "coloc_complete",
    clustering_complete = "clustering_complete",
    compare_rare_complete = "compare_rare_complete"
  ))
}

# Full paths for an LD block. Pass ld_block_data to override the root
# (e.g. main-pipeline tree while worker directories are remapped).
ld_block_file_paths <- function(ld_block = NULL, block_list = NA, ld_block_data = NULL) {
  if (is.null(ld_block_data)) {
    if (is.null(ld_block)) {
      stop("ld_block_file_paths() requires ld_block or ld_block_data")
    }
    ld_info <- ld_block_dirs(ld_block)
    ld_block_data <- ld_info$ld_block_data
    ref_prefix <- ld_info$ld_reference_panel_prefix
  } else if (!is.null(ld_block)) {
    ref_prefix <- glue::glue("{ld_reference_panel_dir}{ld_block}")
  } else {
    ref_prefix <- NULL
  }

  names <- ld_block_file_basenames(block_list)
  paths <- list(
    ld_block = ld_block,
    ld_block_data = ld_block_data,
    ld_reference_panel_prefix = ref_prefix,
    extracted_studies = file.path(ld_block_data, names$extracted_studies),
    standardised_studies = file.path(ld_block_data, names$standardised_studies),
    standardised_skipped = file.path(ld_block_data, names$standardised_skipped),
    imputed_studies = file.path(ld_block_data, names$imputed_studies),
    finemapped_studies = file.path(ld_block_data, names$finemapped_studies),
    coloc_pairwise = file.path(ld_block_data, names$coloc_pairwise),
    clustered = file.path(ld_block_data, names$clustered),
    igraph_clustered = file.path(ld_block_data, names$igraph_clustered),
    compare_rare_results = file.path(ld_block_data, names$compare_rare_results),
    compare_rare_cached = file.path(ld_block_data, names$compare_rare_cached),
    rare_significant_variants = file.path(ld_block_data, names$rare_significant_variants),
    standardisation_complete = file.path(ld_block_data, names$standardisation_complete),
    imputation_complete = file.path(ld_block_data, names$imputation_complete),
    finemapping_complete = file.path(ld_block_data, names$finemapping_complete),
    coloc_complete = file.path(ld_block_data, names$coloc_complete),
    clustering_complete = file.path(ld_block_data, names$clustering_complete),
    compare_rare_complete = file.path(ld_block_data, names$compare_rare_complete)
  )

  if (!is.null(ref_prefix)) {
    paths$ld_matrix_tsv <- glue::glue("{ref_prefix}.tsv")
    paths$ld_matrix_vcor <- glue::glue("{ref_prefix}.unphased.vcor1.gz")
    paths$ld_matrix_vars <- glue::glue("{ref_prefix}.unphased.vcor1.vars")
    paths$ld_matrix_eig <- glue::glue("{ref_prefix}.ldeig.rds")
  }

  return(paths)
}

# Main-pipeline LD-block paths (ignores worker directory remapping).
main_pipeline_ld_block_file_paths <- function(ld_block, block_list = NA) {
  return(ld_block_file_paths(
    ld_block = ld_block,
    block_list = block_list,
    ld_block_data = file.path(data_dir, "ld_blocks", ld_block)
  ))
}

# GWAS-upload worker LD-block paths for a specific upload GUID.
gwas_upload_ld_block_file_paths <- function(guid, ld_block, block_list = NA) {
  return(ld_block_file_paths(
    ld_block = ld_block,
    block_list = block_list,
    ld_block_data = file.path(gwas_upload_dir, "ld_blocks", "gwas_upload", guid, ld_block)
  ))
}

pipeline_metadata_file_paths <- function() {
  return(list(
    studies_to_process = glue::glue("{pipeline_metadata_dir}studies_to_process.tsv"),
    updated_ld_blocks = glue::glue("{pipeline_metadata_dir}updated_ld_blocks_to_colocalise.tsv")
  ))
}

construct_ld_block <- function(ancestry, chr, start, stop) {
  block <- ld_block_string(ancestry, chr, start, stop)
  ld_info <- ld_block_dirs(block)
  ld_info <- dplyr::bind_cols(ld_info, data.frame(ancestry = ancestry, chr = chr, start = start, stop = stop))
  return(ld_info)
}

ld_block_string <- function(ancestry, chr, start, stop) {
  return(glue::glue("{ancestry}/{chr}/{start}-{stop}"))
}

ld_block_components <- function(ld_block) {
  components <- strsplit(ld_block, "[/-]")[[1]]
  return(data.frame(
    ancestry = components[1],
    chr = components[2],
    start = as.numeric(components[3]),
    stop = as.numeric(components[4])
  ))
}

flattened_ld_block_name <- function(ld_block_string) {
  return(gsub("[/-]", "_", ld_block_string))
}

update_directories_for_worker <- function(worker_guid) {
  ld_block_data_dir <<- glue::glue("{gwas_upload_dir}ld_blocks/gwas_upload/{worker_guid}/")
  extracted_study_dir <<- glue::glue("{gwas_upload_dir}gwas_upload/{worker_guid}/")
  pipeline_metadata_dir <<- glue::glue("{gwas_upload_dir}pipeline_metadata/gwas_upload/{worker_guid}/")
  return()
}

# Worker finemapped study file paths are stored relative to data_dir.
resolve_worker_file_paths <- function(finemapped_studies) {
  return(
    finemapped_studies |>
      dplyr::mutate(
        file = dplyr::case_when(
          grepl("^gwas_upload", file) ~ glue::glue("{data_dir}/{file}"),
          grepl("^study", file) ~ glue::glue("{data_dir}/{file}"),
          TRUE ~ file
        ),
        file_with_lbfs = dplyr::case_when(
          is.na(file_with_lbfs) ~ NA_character_,
          grepl("^gwas_upload", file_with_lbfs) ~ glue::glue("{data_dir}/{file_with_lbfs}"),
          grepl("^study", file_with_lbfs) ~ glue::glue("{data_dir}/{file_with_lbfs}"),
          TRUE ~ file_with_lbfs
        ),
        svg_file = dplyr::case_when(
          is.na(svg_file) ~ NA_character_,
          grepl("^gwas_upload", svg_file) ~ glue::glue("{data_dir}/{svg_file}"),
          grepl("^study", svg_file) ~ glue::glue("{data_dir}/{svg_file}"),
          TRUE ~ svg_file
        )
      )
  )
}

diff_time_taken <- function(start_time) {
  return(hms::as_hms(difftime(Sys.time(), start_time)))
}

safe_lapply <- function(X, FUN, ...) {
  return(lapply(X, function(x) {
    return(tryCatch(
      FUN(x, ...),
      error = function(e) {
        stop("An error occurred: ", conditionMessage(e))
      }
    ))
  }))
}

replace_except_first_two_dashes <- function(x) {
  dash_positions <- gregexpr("-", x)[[1]]
  if (length(dash_positions) <= 2) {
    return(x)
  }
  result <- x
  for (i in 3:length(dash_positions)) {
    pos <- dash_positions[i]
    substr(result, pos, pos) <- "_"
  }
  return(result)
}

is_study_blocked <- function(block_list, study_name, cis_trans) {
  if (is.null(block_list) || nrow(block_list) == 0) {
    return(rep(FALSE, length(study_name)))
  }
  cis_trans <- if (is.null(cis_trans)) rep(NA_character_, length(study_name)) else as.character(cis_trans)

  block_cis <- as.character(block_list[["cis_trans"]])
  any_cis_trans <- is.na(block_cis) | block_cis == "NA" | trimws(block_cis) == ""

  # Most block list rows are one whole study name ("^name$"), which are all looked up at once: a grepl per row takes
  # minutes over the millions of study names in compile_results.R
  whole_name <- any_cis_trans & grepl("^\\^[A-Za-z0-9_.-]+\\$$", block_list[["id_pattern"]])
  blocked <- study_name %in% gsub("[$^]", "", block_list[["id_pattern"]][whole_name])

  # The other rows are one vectorised grepl each over the distinct names, as millions of coloc pairs share a few
  # thousand study names
  unique_names <- unique(study_name)
  name_index <- match(study_name, unique_names)
  for (j in which(!whole_name)) {
    pattern_regex <- gsub("\\.", "\\\\.", gsub("\\*", ".*", block_list[["id_pattern"]][j]))
    matches <- grepl(pattern_regex, unique_names)[name_index]
    if (!any_cis_trans[j]) {
      matches <- matches & !is.na(cis_trans) & cis_trans == block_cis[j]
    }
    blocked <- blocked | matches
  }
  return(blocked)
}

# default_block_list.csv is used by every main run, so it keeps the unsuffixed file names
get_block_list_name <- function(block_list) {
  if (!is.null(block_list) && !is.na(block_list) && file.exists(block_list)) {
    if (basename(block_list) == "default_block_list.csv") {
      return(NULL)
    }
    return(sub("_block_list.csv", "", basename(block_list)))
  }
  return(NULL)
}

# Builds a gene-name -> gene_annotations.id lookup that also resolves HGNC
# aliases (from gene_info.tsv gene_alias) and bare ENSG ids (for rows that
# still carry a gene's old ENSG-id display name). Primary symbols always win;
# an alias that collides with a primary symbol, or that maps to more than one
# gene, is left unmapped to avoid wrong links. This keeps name-based joins
# (e.g. study extractions that still carry old symbols such as BVES) pointing
# at the right gene after gene names are re-synced to current HGNC symbols.
build_gene_name_lookup <- function(gene_annotations) {
  symbols <- data.frame(
    gene_name = gene_annotations$gene,
    gene_id = gene_annotations$id,
    stringsAsFactors = FALSE
  )
  ensembl_names <- data.frame(
    gene_name = gene_annotations$ensembl_id,
    gene_id = gene_annotations$id,
    stringsAsFactors = FALSE
  )

  alias_rows <- gene_annotations[
    !is.na(gene_annotations$gene_alias) & gene_annotations$gene_alias != "",
  ]
  if (nrow(alias_rows) > 0) {
    parts <- strsplit(as.character(alias_rows$gene_alias), "\\s*,\\s*")
    alias_df <- data.frame(
      gene_name = trimws(unlist(parts)),
      gene_id = rep(alias_rows$id, lengths(parts)),
      stringsAsFactors = FALSE
    )
    alias_df <- alias_df[alias_df$gene_name != "", ]
    # a primary symbol always wins; drop alias names that collide with a symbol
    alias_df <- alias_df[!alias_df$gene_name %in% symbols$gene_name, ]
    lookup <- rbind(symbols, ensembl_names, alias_df)
  } else {
    lookup <- rbind(symbols, ensembl_names)
  }

  # drop names that map to more than one gene (ambiguous aliases)
  n_per_name <- table(lookup$gene_name)
  lookup <- lookup[lookup$gene_name %in% names(n_per_name)[n_per_name == 1], ]
  rownames(lookup) <- NULL
  return(tibble::as_tibble(lookup))
}

# A QTL credible set tagged trans becomes cis when its lead SNP is within this distance of its own gene's body (and,
# for genome-wide BESD studies, a cis one further away becomes trans)
cis_max_distance_from_gene <- 1000000

#' Gene body (GRCh38, from gene_info.tsv) for each QTL study, matched on ensg first and then on gene symbol or alias,
#' the same way create_db_from_results.R assigns studies.gene_id. Methylation and gene-less studies get NA.
#' genome_wide_besd is TRUE for BESD studies whose metadata .json has cis_trans = "cis_trans" (deCODE, UKB-PPP): their
#' cis label covers the whole LD block of the top hit in the +-2Mb SMR window, however far it reaches.
#' @param studies data.frame with study_name, data_type, data_format and study_location columns, and gene and ensg
#'   columns if any study has them
load_study_gene_positions <- function(studies) {
  # only QTLs have a gene, and a batch without BESD studies has no ensg column
  studies <- dplyr::filter(studies, data_type %in% qtl_data_types)
  if (!"gene" %in% colnames(studies)) {
    studies <- dplyr::mutate(studies, gene = NA_character_)
  }
  if (!"ensg" %in% colnames(studies)) {
    studies <- dplyr::mutate(studies, ensg = NA_character_)
  }

  besd_metadata_files <- unique(paste0(studies$study_location[studies$data_format == data_formats$besd], ".json"))
  is_genome_wide <- vapply(besd_metadata_files, function(file) {
    return(file.exists(file) && identical(jsonlite::fromJSON(file)$cis_trans, cis_trans$cis_trans))
  }, logical(1))
  genome_wide_besd_files <- besd_metadata_files[is_genome_wide]

  gene_info <- vroom::vroom(file.path(variant_annotation_dir, "gene_info.tsv"), show_col_types = FALSE) |>
    dplyr::select(ensembl_id, gene, gene_alias, chr, start, stop)
  name_lookup <- gene_info |>
    dplyr::mutate(id = ensembl_id) |>
    build_gene_name_lookup() |>
    dplyr::rename(ensembl_id_from_name = gene_id)

  gene_positions <- studies |>
    dplyr::distinct(study_name, .keep_all = TRUE) |>
    dplyr::mutate(gene = as.character(gene), ensg = as.character(ensg)) |>
    dplyr::left_join(name_lookup, by = c("gene" = "gene_name")) |>
    dplyr::mutate(
      ensembl_id = dplyr::case_when(
        data_type == data_types$methylation ~ NA_character_,
        ensg %in% gene_info$ensembl_id ~ ensg,
        TRUE ~ ensembl_id_from_name
      )
    ) |>
    dplyr::left_join(
      dplyr::select(gene_info, ensembl_id, gene_chr = chr, gene_start = start, gene_stop = stop),
      by = "ensembl_id"
    ) |>
    dplyr::mutate(
      genome_wide_besd = data_format == data_formats$besd & paste0(study_location, ".json") %in% genome_wide_besd_files
    ) |>
    dplyr::select(study_name, gene_chr, gene_start, gene_stop, genome_wide_besd)
  return(gene_positions)
}

#' A trans credible set becomes cis if bp is within cis_max_distance_from_gene of the gene body.
#' cis labels from the QTL source are kept, however far from the gene, except for genome-wide BESD studies, whose cis
#' credible sets become trans when bp is further than cis_max_distance_from_gene from the gene body. Rows with no
#' current label (non-QTL studies) or no gene position keep their current label.
cis_trans_by_gene_distance <- function(current_cis_trans, chr, bp, gene_chr, gene_start, gene_stop, genome_wide_besd) {
  distance_from_gene <- pmax(gene_start - bp, bp - gene_stop, 0)
  is_cis <- as.character(chr) == as.character(gene_chr) & distance_from_gene <= cis_max_distance_from_gene
  new_cis_trans <- ifelse(is_cis, cis_trans$cis_only, cis_trans$trans_only)
  keep_source_cis <- current_cis_trans == cis_trans$cis_only & !dplyr::coalesce(genome_wide_besd, FALSE)
  keep_current <- is.na(current_cis_trans) | keep_source_cis | is.na(gene_chr) | is.na(bp)
  return(ifelse(keep_current, current_cis_trans, new_cis_trans))
}
