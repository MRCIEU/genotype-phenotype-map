# Formats QTL summary statistics (tsv, csv, parquet, or anything a command can print as a table) as the .esd, .flist and
# .json files that make_besd.sh turns into BESDs. See README.md.
# Run from the repository root, inside the pipeline image. The manifest has one row per input: see README.md.
source("pipeline_steps/constants.R")
source("pipeline_steps/common_extraction_functions.R")
# 16000000 must not be written as 1.6e+07: smr reads that as position 1
options(scipen = 999)

# ---- Edit this part for each source ----------------------------------------------------------------------------------
# These values are for the GTEx proteins: see sources.md for the other sources.

# Column of the source that holds each field. CHR, BP, EA (effect allele), OA, BETA, SE and PROBE are needed, but
# adapt_source can also make them. EAF, P, ENSG, GENE, PROBE_CHR, PROBE_BP and STRAND are used if the source has them.
# Columns that only adapt_source needs can have any other name
columns <- c(
  VARIANT = "SNP", CHR = "CHR", BP = "BP", EA = "A1", N = "NMISS", BETA = "BETA", T_STATISTIC = "STAT",
  GENE = "gene_name"
)

# Whatever the column names cannot express. dat is a data.table with the names above, dataset is the row of the
# manifest. README.md has examples
adapt_source <- function(dat, dataset) {
  dat[, c("REF", "ALT") := data.table::tstrsplit(VARIANT, "_", fixed = TRUE, keep = 3:4)]
  dat[, OA := data.table::fifelse(EA == ALT, REF, ALT)]
  dat[, SE := abs(BETA / T_STATISTIC)]
  # The source's P has 4 digits, so close to 1 it cannot give back the SE
  dat[, P := 2 * pt(-abs(T_STATISTIC), N - as.integer(dataset$model_parameters))]
  proteins <- data.table::fread(dataset$protein_file, select = c("gene_name", "gene_id"))
  dat[proteins, on = c(GENE = "gene_name"), PROBE := i.gene_id]
  return(dat)
}

# ---- The rest is the same for every source ---------------------------------------------------------------------------

parser <- argparser::arg_parser("Format QTL summary statistics as SMR .esd, .flist and .json files")
parser <- argparser::add_argument(parser, "--manifest", help = "Table with a row per input, see README.md")
parser <- argparser::add_argument(parser, "--work_dir", help = "Folder for the esd/ and flists/ output")
parser <- argparser::add_argument(parser, "--reference_build", help = "Build of the source: GRCh37 or GRCh38")
parser <- argparser::add_argument(parser, "--jobs", help = "Outputs to format at once", default = 1)
args <- argparser::parse_args(parser)

manifest_columns <- c(
  "output", "input", "command", "tissue", "cell_type", "sample_size", "ancestry", "cis_trans", "category"
)
probe_columns <- c("ENSG", "GENE", "PROBE_CHR", "PROBE_BP", "STRAND")

main <- function() {
  manifest <- read_manifest()
  genes <- load_genes()
  dir.create(file.path(args$work_dir, "flists"), recursive = TRUE, showWarnings = FALSE)

  results <- parallel::mclapply(split(manifest, by = "output"), function(datasets) {
    return(try(format_output(datasets, genes)))
  }, mc.cores = args$jobs, mc.preschedule = FALSE)

  failed <- vapply(results, function(result) is.null(result) || inherits(result, "try-error"), logical(1))
  if (any(failed)) stop("Failed: ", paste(names(results)[failed], collapse = ", "))
  message("Formatted all ", length(results), " outputs. Run make_besd.sh next.")
  return(invisible(NULL))
}

read_manifest <- function() {
  if (!args$reference_build %in% c(reference_builds$GRCh37, reference_builds$GRCh38)) {
    stop("--reference_build must be GRCh37 or GRCh38")
  }
  manifest <- data.table::fread(args$manifest, sep = "\t", colClasses = "character", na.strings = "")
  for (column in setdiff(manifest_columns, names(manifest))) {
    data.table::set(manifest, j = column, value = NA_character_)
  }
  manifest[is.na(ancestry), ancestry := "EUR"]
  manifest[is.na(category), category := study_categories$continuous]

  if (anyNA(manifest[, .(output, tissue, sample_size, cis_trans)]) || anyNA(as.integer(manifest$sample_size))) {
    stop("Every row of the manifest needs an output, tissue, sample_size and cis_trans")
  }
  if (any(is.na(manifest$input) == is.na(manifest$command))) stop("Every row needs either an input or a command")
  if (!all(manifest$cis_trans %in% unlist(cis_trans))) stop("cis_trans must be cis, trans or cis_trans")
  new_cell_types <- setdiff(na.omit(manifest$cell_type), cell_types)
  if (length(new_cell_types) > 0) {
    stop("Not in cell_types of pipeline_steps/constants.R: ", paste(new_cell_types, collapse = ", "))
  }
  return(manifest)
}

# GRCh38 transcription start and strand of each gene. gene_name_map_full.tsv also has genes that Ensembl has retired
load_genes <- function() {
  gene_info <- data.table::fread(file.path(variant_annotation_dir, "gene_info.tsv"), colClasses = c(chr = "character"))
  gene_info <- gene_info[, .(
    ENSG = ensembl_id,
    gene_name = gene,
    gene_chr = chr,
    gene_bp = data.table::fifelse(strand == -1, stop, start),
    gene_strand = data.table::fifelse(strand == -1, "-", "+")
  )]
  name_map <- data.table::fread(file.path(liftover_dir, "gene_name_map_full.tsv"), colClasses = c(CHR = "character"))
  name_map <- name_map[!ENSEMBL_ID %in% gene_info$ENSG, .(
    ENSG = ENSEMBL_ID, gene_name = GENE_NAME, gene_chr = CHR, gene_bp = BP_START, gene_strand = NA_character_
  )]
  genes <- unique(rbind(gene_info, name_map), by = "ENSG")
  # Genes on an alternate contig are placed by their variants instead
  genes[!gene_chr %in% c(1:22, "X", "Y", "MT"), `:=`(gene_chr = NA_character_, gene_bp = NA_integer_)]
  return(genes)
}

# An output has several rows in the manifest if the source has a file per probe
format_output <- function(datasets, genes) {
  output <- datasets$output[1]
  flist_file <- file.path(args$work_dir, "flists", paste0(output, ".flist"))
  json_file <- file.path(args$work_dir, "flists", paste0(output, ".json"))
  if (file.exists(flist_file) && file.exists(json_file)) {
    message("Skipping ", output, ": it already exists")
    return(output)
  }

  esd_dir <- file.path(args$work_dir, "esd", output)
  dir.create(esd_dir, recursive = TRUE, showWarnings = FALSE)
  flist <- lapply(seq_len(nrow(datasets)), function(i) format_dataset(datasets[i], genes, esd_dir)) |>
    data.table::rbindlist()
  if (nrow(flist) == 0) stop("No probes left for ", output)
  if (anyDuplicated(flist$ProbeID)) stop("Several inputs of ", output, " have the same probe")
  data.table::fwrite(flist[order(Chr, ProbeBp)], flist_file, sep = "\t")

  metadata <- as.list(datasets[1, .(cell_type, tissue, sample_size = as.integer(sample_size), ancestry, cis_trans,
                                    category)])
  jsonlite::write_json(metadata[!is.na(metadata)], json_file, pretty = TRUE, auto_unbox = TRUE)
  return(output)
}

format_dataset <- function(dataset, genes, esd_dir) {
  dat <- read_source(dataset)
  # One file per probe: the manifest has the probe's columns instead
  for (column in intersect(names(dataset), c("PROBE", probe_columns))) {
    data.table::set(dat, j = column, value = dataset[[column]])
  }
  rows_read <- nrow(dat)
  dat <- adapt_source(dat, dataset) |>
    clean_variants()
  rows_cleaned <- nrow(dat)

  if (args$reference_build == reference_builds$GRCh37) {
    dat <- lift_to_grch38(dat)
  }
  rows_lifted <- nrow(dat)
  if (rows_lifted == 0) stop("No usable variants: ", rows_read, " rows read, ", rows_cleaned, " with valid values")

  probes <- annotate_probes(dat, genes, dataset$cis_trans)
  # Cis variants can only be on their gene's chromosome
  dat <- merge(dat[, !intersect(probe_columns, names(dat)), with = FALSE], probes, by = "PROBE")
  if (dataset$cis_trans == cis_trans$cis_only) {
    dat <- dat[CHR == PROBE_CHR]
  }

  dat <- standardise_alleles(dat) |>
    data.table::as.data.table()
  # Two source variants can end up as the same GRCh38 SNP
  data.table::setorder(dat, PROBE_ID, P)
  dat <- unique(dat, by = c("PROBE_ID", "SNP"))
  data.table::setorder(dat, PROBE_ID, BP)

  dat[, data.table::fwrite(
    .(Chr = CHR, SNP = SNP, Bp = BP, A1 = EA, A2 = OA, Freq = EAF, Beta = BETA, se = SE, p = P),
    file.path(esd_dir, paste0(PROBE_ID, ".esd")),
    sep = "\t",
    na = "NA",
    quote = FALSE
  ), by = PROBE_ID]

  message(
    dataset$output, ": ", rows_read, " rows read, ", rows_cleaned, " usable, ", rows_lifted, " on GRCh38, ", nrow(dat),
    " written for ", data.table::uniqueN(dat$PROBE_ID), " probes"
  )
  return(unique(dat, by = "PROBE_ID")[, .(
    Chr = PROBE_CHR,
    ProbeID = PROBE_ID,
    GeneticDistance = 0,
    ProbeBp = PROBE_BP,
    Gene = GENE,
    Orientation = STRAND,
    PathOfEsd = file.path(esd_dir, paste0(PROBE_ID, ".esd"))
  )])
}

read_source <- function(dataset) {
  if (!is.na(dataset$command)) {
    return(data.table::fread(cmd = dataset$command, select = unname(columns), col.names = names(columns)))
  }
  files <- Sys.glob(dataset$input)
  if (length(files) == 0) stop("No file matches ", dataset$input)
  return(lapply(files, function(file) {
    if (!grepl("\\.parquet$", file)) {
      return(data.table::fread(
        cmd = paste("zcat -f", shQuote(file)), select = unname(columns), col.names = names(columns)
      ))
    }
    connection <- DBI::dbConnect(duckdb::duckdb())
    on.exit(DBI::dbDisconnect(connection, shutdown = TRUE))
    selected <- paste0("\"", columns, "\" AS \"", names(columns), "\"", collapse = ", ")
    query <- paste0("SELECT ", selected, " FROM read_parquet(", DBI::dbQuoteString(connection, file), ")")
    return(data.table::as.data.table(DBI::dbGetQuery(connection, query)))
  }) |> data.table::rbindlist())
}

clean_variants <- function(dat) {
  missing_columns <- setdiff(c("CHR", "BP", "EA", "OA", "BETA", "SE", "PROBE"), names(dat))
  if (length(missing_columns) > 0) stop("The source has no ", paste(missing_columns, collapse = ", "))
  if (!"EAF" %in% names(dat)) dat[, EAF := NA_real_]
  if (!"P" %in% names(dat)) dat[, P := NA_real_]

  dat[, CHR := suppressWarnings(as.integer(sub("^chr", "", CHR)))]
  dat <- dat[CHR %in% 1:22]
  numeric_columns <- intersect(c("BP", "EAF", "BETA", "SE", "P", "PROBE_BP"), names(dat))
  dat[, (numeric_columns) := lapply(.SD, as.numeric), .SDcols = numeric_columns]
  dat[, `:=`(BP = as.integer(BP), EA = toupper(EA), OA = toupper(OA))]
  dat <- dat[
    !is.na(BP) & is.finite(BETA) & is.finite(SE) & SE > 0 & !is.na(PROBE) & PROBE != "" & EA != OA &
      grepl("^[ACGT]+$", EA) & grepl("^[ACGT]+$", OA)
  ]

  # smr --make-besd replaces the SE by abs(BETA) / z, with z from P. So P has to be the two-sided P of BETA and SE
  dat[is.na(P), P := 2 * pnorm(-abs(BETA / SE))]
  z_ratio <- dat[P > 1e-300 & P < 0.1, median(abs(BETA / SE) / abs(qnorm(P / 2)))]
  if (!is.na(z_ratio) && abs(z_ratio - 1) > 0.1) {
    stop("P does not fit BETA and SE: their z scores are ", signif(z_ratio, 3), " times those of P. See README.md")
  }
  # Below 1e-150 smr keeps the SE. A probe with such a P keeps it for all of its variants, or its SEs would jump there
  dat[, lowest_p := min(P), by = PROBE]
  dat[lowest_p < 1e-150, P := 2 * pnorm(-abs(BETA / SE))]
  dat[, lowest_p := NULL]
  return(dat)
}

# Unlike convert_dataframe_reference_build, this follows the strand: on an inverted segment the alleles of SNVs are
# complemented, and indels are dropped. Probe positions from the source are lifted too
lift_to_grch38 <- function(dat) {
  lifted <- lift_positions(unique(dat[, .(CHR, BP)]))
  dat <- merge(dat, lifted, by = c("CHR", "BP"))
  dat <- dat[inverted == FALSE | (nchar(EA) == 1 & nchar(OA) == 1)]
  dat[inverted == TRUE, `:=`(EA = chartr("ACGT", "TGCA", EA), OA = chartr("ACGT", "TGCA", OA))]
  dat[, `:=`(BP = lifted_bp, lifted_bp = NULL, inverted = NULL)]

  if ("PROBE_BP" %in% names(dat)) {
    probes <- dat[, .(PROBE_CHR = if ("PROBE_CHR" %in% names(dat)) PROBE_CHR[1] else CHR[1], BP = PROBE_BP[1]),
      by = PROBE
    ]
    probes[, `:=`(CHR = suppressWarnings(as.integer(sub("^chr", "", PROBE_CHR))), BP = as.integer(BP))]
    probes <- merge(probes, lift_positions(unique(probes[!is.na(CHR) & !is.na(BP), .(CHR, BP)])), by = c("CHR", "BP"))
    # Probes that do not lift get their gene's position instead, in annotate_probes
    dat[, PROBE_BP := probes$lifted_bp[match(PROBE, probes$PROBE)]]
  }
  return(dat)
}

lift_positions <- function(positions) {
  grch37_bed <- withr::local_tempfile(fileext = ".bed")
  grch38_bed <- withr::local_tempfile(fileext = ".bed")
  unmapped_bed <- withr::local_tempfile(fileext = ".bed")
  data.table::fwrite(
    positions[, .(paste0("chr", CHR), BP - 1L, BP, paste0(CHR, ":", BP), 0, "+")],
    grch37_bed,
    sep = "\t",
    col.names = FALSE
  )
  liftover_arguments <- c(grch37_bed, available_liftover_conversions$GRCh37GRCh38, grch38_bed, unmapped_bed)
  if (system2(paste0(liftover_dir, "liftOver"), liftover_arguments, stderr = FALSE) != 0) stop("liftOver failed")
  lifted <- data.table::fread(grch38_bed, header = FALSE)
  lifted[, c("CHR", "BP") := data.table::tstrsplit(V4, ":", type.convert = TRUE)]
  return(lifted[V1 == paste0("chr", CHR), .(CHR, BP, lifted_bp = V3, inverted = V6 == "-")])
}

# The source's own probe position comes first (an sQTL or caQTL is not at its gene's start), then the gene's start,
# then, for cis, the middle of the tested variants. Names come from gene_info first, as the source's can be outdated
annotate_probes <- function(dat, genes, dataset_cis_trans) {
  available_columns <- intersect(probe_columns, names(dat))
  probes <- dat[, c(
    lapply(.SD, function(column) as.character(column[1])),
    list(modal_chr = as.character(which.max(tabulate(CHR))), middle_bp = round(mean(range(BP))))
  ), by = PROBE, .SDcols = available_columns]
  for (column in setdiff(probe_columns, available_columns)) {
    data.table::set(probes, j = column, value = NA_character_)
  }

  probes[is.na(ENSG) & grepl("ENSG\\d+", PROBE), ENSG := sub(".*(ENSG\\d+).*", "\\1", PROBE)]
  probes[, ENSG := sub("\\..*", "", ENSG)]
  probes <- merge(probes, genes, by = "ENSG", all.x = TRUE)
  is_cis <- dataset_cis_trans == cis_trans$cis_only
  probes[, `:=`(
    PROBE_CHR = dplyr::coalesce(sub("^chr", "", PROBE_CHR), gene_chr, if (is_cis) modal_chr else NA_character_),
    PROBE_BP = dplyr::coalesce(as.numeric(PROBE_BP), gene_bp, if (is_cis) middle_bp else NA_real_),
    GENE = dplyr::coalesce(gene_name, dplyr::na_if(GENE, ""), ENSG, PROBE),
    STRAND = dplyr::coalesce(STRAND, gene_strand, "N")
  )]
  unplaced <- probes[!PROBE_CHR %in% 1:22 | is.na(PROBE_BP), PROBE]
  if (length(unplaced) > 0) {
    message("Dropped ", length(unplaced), " probes without a position on chr1-22, e.g. ", unplaced[1])
  }
  probes <- probes[!PROBE %in% unplaced]

  # identify_studies_to_process.R takes the gene from the ENSG in the probe id
  probes[, PROBE_ID := sub("^(ENSG\\d+)\\.\\d+$", "\\1", PROBE)]
  probes[!is.na(ENSG) & !grepl("ENSG\\d+", PROBE_ID), PROBE_ID := paste0(PROBE_ID, ":", ENSG)]
  if (any(grepl("[[:space:]/]", probes$PROBE_ID))) stop("Probe ids cannot have spaces or slashes")
  probes[, `:=`(PROBE_CHR = as.integer(PROBE_CHR), PROBE_BP = as.integer(PROBE_BP))]
  return(probes[, .(PROBE, PROBE_ID, GENE, PROBE_CHR, PROBE_BP, STRAND)])
}

main()
