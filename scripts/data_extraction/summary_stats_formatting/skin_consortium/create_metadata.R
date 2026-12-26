# Creates metadata.csv for the skin genetics consortium GWAS (summary_stats data_format), from the local copy of the
# EUR files that have a JSON. Only the 96 *_EUR.tsv.gz files with a JSON are in scope.
#
# Copy the data first (the source directory is not ours, and is on NFS):
#   src=/projects/MRC_IEU/research/projects/ieu3/p1/047/working/data/GWAS/Meta-analyses
#   dest=/local-scratch/data/hg38/skin-consortium
#   mkdir -p $dest && rsync -a $src/json_files $dest/
#   for json in $src/json_files/*.json; do rsync -a $src/$(basename $json .json).tsv.gz $dest/; done
#
# Usage (from the repository root):
#   Rscript scripts/data_extraction/summary_stats_formatting/skin_consortium/create_metadata.R

data_location <- "/local-scratch/data/hg38/skin-consortium"
json_dir <- file.path(data_location, "json_files")
metadata_file <- file.path(data_location, "metadata.csv")

# Abbreviated NAMEs that sentence case can't decode. Codes not listed here keep their plain text, to be reviewed.
trait_name_overrides <- c(
  ACTINIC_KER = "Actinic keratosis",
  ALLERGIC_DERM = "Allergic dermatitis",
  ATOPIC_DERM = "Atopic dermatitis",
  BC_CANCER = "Basal cell carcinoma",
  BUL_PEMPHIGOID = "Bullous pemphigoid",
  CONTACT_DERM = "Contact dermatitis",
  CYST_EPIDERMAL = "Epidermal cyst",
  CYST_FOLLICULAR = "Follicular cyst",
  CYST_PILAR = "Pilar cyst",
  CYTST_PILONIDAL = "Pilonidal cyst",
  ERYTHEMA_MULTI = "Erythema multiforme",
  ERYTHEMA_UNSPEC = "Erythema, unspecified",
  FUNGAL_INF = "Fungal infection",
  GUTTATE_PSOR = "Guttate psoriasis",
  HERPESVIRAL_INF = "Herpesviral infection",
  HERPETIFORMIS_DERM = "Dermatitis herpetiformis",
  HID_SUPP = "Hidradenitis suppurativa",
  HTS_KELOID = "Hypertrophic scar or keloid",
  IRRITANT_DERM = "Irritant dermatitis",
  LIPOIDICA = "Necrobiosis lipoidica",
  LSC_PRURIGO = "Lichen simplex chronicus and prurigo",
  MELANOMA_MALIGNT = "Malignant melanoma",
  MELANOMA_SITU = "Melanoma in situ",
  MOLLUSCUM = "Molluscum contagiosum",
  OTHER_DERM = "Other dermatitis",
  OTHER_HYPERPIG = "Other hyperpigmentation",
  PALMOPLANTAR_PSOR = "Palmoplantar psoriasis",
  PRURIGO_NOD = "Prurigo nodularis",
  PSOR = "Psoriasis",
  PSOR_ARTH = "Psoriatic arthritis",
  PSOR_VULGARIS = "Psoriasis vulgaris",
  SC_CANCER = "Squamous cell carcinoma",
  SEBORRHOEIC_DERM = "Seborrhoeic dermatitis",
  SEBORRHOEIC_KER = "Seborrhoeic keratosis",
  SJS_LYELL = "Stevens-Johnson syndrome and toxic epidermal necrolysis",
  SUBSTANCE_DERM = "Dermatitis due to substances taken internally",
  ZOSTER = "Herpes zoster"
)

main <- function() {
  json_files <- list.files(json_dir, pattern = "\\.json$", full.names = TRUE)
  if (length(json_files) == 0) stop(glue::glue("No JSON files found in {json_dir}"))

  metadata <- lapply(json_files, function(json_file) {
    json <- jsonlite::fromJSON(json_file)
    if (json$ANCESTRY != "EUR" || json$BUILD != "GRCh38") {
      stop(glue::glue("{basename(json_file)} is not EUR / GRCh38: {json$ANCESTRY} / {json$BUILD}"))
    }

    file_location <- glue::glue("{json$NAME}_EUR.tsv.gz")
    if (!file.exists(file.path(data_location, file_location))) {
      stop(glue::glue("Summary stats file is missing: {file.path(data_location, file_location)}"))
    }

    message(glue::glue("Reading sample size from {file_location}"))
    n <- vroom::vroom(file.path(data_location, file_location), col_select = "n", show_col_types = F)$n

    return(data.frame(
      study_name = paste0("skin-consortium-", gsub("_", "-", tolower(json$NAME)), "-eur"),
      file_location = file_location,
      trait = create_trait_name(json$NAME),
      sample_size = max(n, na.rm = TRUE),
      category = ifelse(json$TYPE == "BINARY", "categorical", "continuous"),
      file_type = "csv",
      source = "skin_consortium",
      name = "Skin Genetics Consortium",
      url = "",
      doi = "",
      CHR = json$CHR,
      BP = json$BP,
      EA = json$EA,
      OA = json$OA,
      P = json$P,
      BETA = json$BETA,
      SE = json$SE,
      N = "n"
    ))
  }) |>
    dplyr::bind_rows()

  vroom::vroom_write(metadata, metadata_file, delim = ",")
  message(glue::glue("Wrote {nrow(metadata)} studies to {metadata_file}"))
  return(invisible(NULL))
}

create_trait_name <- function(name) {
  is_rerun <- startsWith(name, "RERUN_")
  code <- sub("^RERUN_", "", name)

  if (code %in% names(trait_name_overrides)) {
    trait <- trait_name_overrides[[code]]
  } else {
    trait <- tolower(gsub("_", " ", code))
    trait <- paste0(toupper(substr(trait, 1, 1)), substr(trait, 2, nchar(trait)))
  }

  if (is_rerun) {
    trait <- paste(trait, "(rerun)")
  }
  return(trait)
}

invisible(main())
