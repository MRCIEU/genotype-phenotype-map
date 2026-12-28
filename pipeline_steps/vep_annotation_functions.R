# Shared Ensembl VEP annotation code, used by annotate_new_variants.R and scripts/data_formatting/vep/format_vep_data.R.
# New annotations use VEP 112 offline, with the cache and FASTA in variant_annotation_dir (see
# scripts/data_formatting/vep/README.md).

vep_annotations_file <- file.path(variant_annotation_dir, "vep_annotations_hg38.tsv.gz")
vep_cache_version <- 112
vep_fasta_file <- file.path(variant_annotation_dir, "Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz")

#' extract_columns: formats VEP output (one row per variant, from --pick) into vep_annotations_hg38.tsv.gz columns
extract_columns <- function(vep) {
  return(vep |>
    tidyr::separate(col = "Uploaded_variation", into = c("CHR", "BP", "EA", "OA"), sep = "[:_]", remove = F) |>
    dplyr::mutate(CHR = as.numeric(CHR)) |>
    dplyr::filter(!is.na(CHR) & CHR != 23) |>
    dplyr::mutate(
      impact = stringr::str_extract(Extra, "(?<=IMPACT=)[^;]+"),
      symbol = stringr::str_extract(Extra, "(?<=SYMBOL=)[^;]+"),
      biotype = stringr::str_extract(Extra, "(?<=BIOTYPE=)[^;]+"),
      strand = stringr::str_extract(Extra, "(?<=STRAND=)[^;]+"),
      canonical = stringr::str_extract(Extra, "(?<=CANONICAL=)[^;]+"),
      ref_allele = stringr::str_extract(Extra, "(?<=REF_ALLELE=)[^;]+"),
      all_af = stringr::str_extract(Extra, "(?<=AF=)[^;]+"),
      eur_af = stringr::str_extract(Extra, "(?<=EUR_AF=)[^;]+"),
      eas_af = stringr::str_extract(Extra, "(?<=EAS_AF=)[^;]+"),
      amr_af = stringr::str_extract(Extra, "(?<=AMR_AF=)[^;]+"),
      afr_af = stringr::str_extract(Extra, "(?<=AFR_AF=)[^;]+"),
      sas_af = stringr::str_extract(Extra, "(?<=SAS_AF=)[^;]+"),
      flipped = EA == ref_allele,
      EA_new = ifelse(flipped, OA, EA),
      OA_new = ifelse(flipped, EA, OA),
    ) |>
    dplyr::rename(rsid = Existing_variation, snp = Uploaded_variation) |>
    dplyr::mutate(display_snp = paste0(CHR, ":", BP, " ", OA_new, "/", EA_new)) |>
    dplyr::select(-Location, -Allele, -Feature, -Extra, -EA, -OA) |>
    dplyr::rename(EA = EA_new, OA = OA_new) |>
    dplyr::rename_with(tolower))
}

#' to_vep_input: updates the positions and ref/alt coding of insertions and deletions in VEP default input
#' (chr, pos1, pos2, alleles, strand, name), as specified at
#' https://www.ensembl.org/info/docs/tools/vep/vep_formats.html#default (ported from update_indelpositions.R)
to_vep_input <- function(vep_input) {
  ref <- sub("\\/.*", "", vep_input$alleles)
  alt <- sub(".*\\/", "", vep_input$alleles)

  # An insertion (of any size) is indicated by start coordinate = end coordinate + 1
  is_insertion <- nchar(alt) > 1
  vep_input$pos1 <- ifelse(is_insertion, vep_input$pos1 + 1, vep_input$pos1)
  vep_input$alleles <- ifelse(is_insertion, paste0("-/", substr(alt, 2, nchar(alt))), vep_input$alleles)
  ref <- ifelse(is_insertion, "-", ref)
  alt <- ifelse(is_insertion, substr(alt, 2, nchar(alt)), alt)

  is_deletion <- nchar(ref) > 1
  vep_input$pos1 <- ifelse(is_deletion, vep_input$pos1 + 1, vep_input$pos1)
  vep_input$pos2 <- ifelse(is_deletion, vep_input$pos1 + nchar(ref) - 2, vep_input$pos2)
  vep_input$alleles <- ifelse(is_deletion, paste0(substr(ref, 2, nchar(ref)), "/-"), vep_input$alleles)

  return(vep_input[, c("chr", "pos1", "pos2", "alleles", "strand", "name")])
}

#' run_vep: runs VEP 112 offline on a VEP default input file, with the flags used for the existing annotations
run_vep <- function(input_file, output_file, skipped_variants_file, threads = 4) {
  vep_command <- paste(
    "vep",
    "-i", shQuote(input_file),
    "--offline",
    "--cache",
    "--dir_cache", shQuote(variant_annotation_dir),
    "--cache_version", vep_cache_version,
    "--fasta", shQuote(vep_fasta_file),
    "--assembly GRCh38",
    "--af_1kg",
    "--sift b",
    "--polyphen b",
    "--regulatory",
    "--show_ref_allele",
    "--symbol",
    "--protein",
    "--canonical",
    "--mane",
    "--biotype",
    "--check_ref",
    "--skipped_variants_file", shQuote(skipped_variants_file),
    "--pick",
    "--no_stats",
    "--force_overwrite",
    "--fork", threads,
    "-o", shQuote(output_file)
  )
  message(vep_command)
  status <- system(vep_command)
  if (status != 0 || !file.exists(output_file)) {
    stop("VEP failed with exit status ", status)
  }
  return(invisible(output_file))
}
