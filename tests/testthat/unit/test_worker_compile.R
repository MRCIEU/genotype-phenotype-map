# compile_results() is called in-process by the worker, so it is tested here in-process too, against small hand-made
# finemapped / clustered / pairwise files laid out like a worker run's LD block dirs
library(futile.logger)
flog.threshold(ERROR)
withr::with_dir(pipeline_steps_dir, source("gwas_calculations.R"))
source(file.path(repo_root, "worker", "compile_pipeline_results.R"))
# Set by pipeline_worker.R
assign("parallel_block_processing", 1, envir = globalenv())

worker_guid <- "upload_3"
block_shared <- "EUR/1/16103-1170341"
block_compare_only <- "EUR/1/1170341-1730405"
block_compare_no_group <- "EUR/1/1730405-2000000"
flipped_snp <- "1:1000_A_G"
plain_snp <- "1:2000_A_G"

uid <- function(study, ld_block, cs = 1) {
  return(paste0(study, "_", ld_block, "_", cs))
}

#' Points the worker globals at a fresh worker dir (and a small VEP file), restoring them when the test ends
local_worker_compile <- function(env = parent.frame()) {
  globals <- c("ld_block_data_dir", "extracted_study_dir", "pipeline_metadata_dir", "variant_annotation_dir")
  original <- mget(globals, envir = globalenv())
  withr::defer(list2env(original, envir = globalenv()), envir = env)

  scratch_dir <- file.path(data_dir, "unit_worker_compile")
  for (dir in c(file.path(data_dir, "ld_blocks", "gwas_upload"), file.path(data_dir, "gwas_upload"), scratch_dir)) {
    unlink(dir, recursive = TRUE)
  }
  update_directories_for_worker(worker_guid)
  dir.create(extracted_study_dir, recursive = TRUE, showWarnings = FALSE)

  vep_dir <- file.path(scratch_dir, "variant_annotation")
  dir.create(vep_dir, recursive = TRUE, showWarnings = FALSE)
  assign("variant_annotation_dir", paste0(vep_dir, "/"), envir = globalenv())
  # snp isn't the first column in every version of the annotation file
  vroom::vroom_write(
    data.frame(rsid = c("rs1", "rs2"), flipped = c(TRUE, FALSE), display_snp = NA, snp = c(flipped_snp, plain_snp)),
    file.path(vep_dir, "vep_annotations_hg38.tsv.gz")
  )
  return(scratch_dir)
}

#' Every study's summary stats: beta 0.1, eaf 0.3 at both SNPs
association_file <- function(study) {
  file <- file.path(data_dir, "unit_worker_compile", "associations", paste0(study, ".tsv.gz"))
  if (!file.exists(file)) {
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    vroom::vroom_write(data.frame(SNP = c(flipped_snp, plain_snp), BETA = 0.1, SE = 0.01, EAF = 0.3), file)
  }
  return(file)
}

finemapped_rows <- function(ids) {
  study <- sub("_EUR/.*", "", ids)
  return(data.frame(
    study = study,
    unique_study_id = ids,
    ld_block = sub("^.*_(EUR/[^_]+)_[0-9]+$", "\\1", ids),
    file = vapply(study, association_file, character(1)),
    chr = "1",
    bp = 1000,
    snp = flipped_snp,
    p_value_threshold = lowest_p_value_threshold,
    min_p = 1e-10,
    file_with_lbfs = NA
  ))
}

cluster_rows <- function(ids, component, snp) {
  return(data.frame(
    unique_study_id = ids,
    component = component,
    ld_block = sub("^.*_(EUR/[^_]+)_[0-9]+$", "\\1", ids[1]),
    snp = snp,
    h4_connectedness = 1,
    h3_connectedness = 0
  ))
}

pair_row <- function(id_a, id_b, h4 = 0.9, ignore = FALSE) {
  return(data.frame(
    unique_study_a = id_a,
    study_a = sub("_EUR/.*", "", id_a),
    unique_study_b = id_b,
    study_b = sub("_EUR/.*", "", id_b),
    ignore = ignore,
    PP.H3.abf = 0.05,
    PP.H4.abf = h4,
    ld_block = sub("^.*_(EUR/[^_]+)_[0-9]+$", "\\1", id_a),
    false_positive = FALSE,
    false_negative = FALSE
  ))
}

write_worker_block <- function(ld_block, finemapped, clustered, pairs) {
  paths <- ld_block_file_paths(ld_block)
  dir.create(paths$ld_block_data, recursive = TRUE, showWarnings = FALSE)
  vroom::vroom_write(finemapped, paths$finemapped_studies)
  vroom::vroom_write(clustered, paths$clustered)
  vroom::vroom_write(pairs, paths$coloc_pairwise)
  return(invisible(paths))
}

write_upload_finemapped <- function(guid, ld_block, finemapped) {
  paths <- gwas_upload_ld_block_file_paths(guid, ld_block)
  dir.create(paths$ld_block_data, recursive = TRUE, showWarnings = FALSE)
  vroom::vroom_write(finemapped, paths$finemapped_studies)
  return(invisible(paths))
}

#' upload_3 (the worker) is compared with upload_1 and upload_2:
#' * block_shared: one group with all 3 uploads and ext_x, and one group with upload_1's 2nd signal and ext_y
#' * block_compare_only: upload_1 and ext_z colocalise, but the worker has no signal there
#' * block_compare_no_group: the worker and upload_1 both have signals, but upload_1 is in no group
write_compare_scenario <- function() {
  u3 <- uid("upload_3", block_shared)
  u1 <- uid("upload_1", block_shared)
  u1_2 <- uid("upload_1", block_shared, 2)
  u2 <- uid("upload_2", block_shared)
  ext_x <- uid("ext_x", block_shared)
  ext_y <- uid("ext_y", block_shared)
  write_worker_block(
    block_shared,
    finemapped_rows(c(u3, u1, u1_2, u2, ext_x, ext_y)),
    dplyr::bind_rows(cluster_rows(c(u3, u1, u2, ext_x), 1, flipped_snp), cluster_rows(c(u1_2, ext_y), 2, plain_snp)),
    dplyr::bind_rows(
      pair_row(u3, u1, 0.95),
      pair_row(u3, u2),
      pair_row(u1, u2),
      pair_row(u3, ext_x),
      pair_row(u1, ext_x),
      pair_row(u1, ext_x),
      pair_row(u2, ext_x),
      pair_row(u1_2, ext_y),
      pair_row(ext_x, ext_y),
      pair_row(u3, ext_y, ignore = TRUE),
      pair_row(u1, ext_y, h4 = 0.1)
    )
  )
  write_upload_finemapped("upload_1", block_shared, finemapped_rows(c(u1, u1_2)))
  write_upload_finemapped("upload_2", block_shared, finemapped_rows(u2))

  u1_only <- uid("upload_1", block_compare_only)
  ext_z <- uid("ext_z", block_compare_only)
  write_worker_block(
    block_compare_only,
    finemapped_rows(ext_z),
    cluster_rows(c(u1_only, ext_z), 1, plain_snp),
    pair_row(u1_only, ext_z)
  )
  write_upload_finemapped("upload_1", block_compare_only, finemapped_rows(u1_only))

  u3_no_group <- uid("upload_3", block_compare_no_group)
  u1_no_group <- uid("upload_1", block_compare_no_group)
  ext_w <- uid("ext_w", block_compare_no_group)
  write_worker_block(
    block_compare_no_group,
    finemapped_rows(c(u3_no_group, u1_no_group, ext_w)),
    cluster_rows(c(u3_no_group, ext_w), 1, plain_snp),
    dplyr::bind_rows(pair_row(u3_no_group, ext_w), pair_row(u1_no_group, ext_w, h4 = 0.3))
  )
  write_upload_finemapped("upload_1", block_compare_no_group, finemapped_rows(u1_no_group))
  return(invisible(NULL))
}

worker_gwas_info <- function(compare_guids) {
  return(list(metadata = list(
    guid = worker_guid,
    p_value_threshold = lowest_p_value_threshold,
    compare_with_upload_guids = compare_guids
  )))
}

group_members <- function(groups) {
  members <- groups |>
    dplyr::group_by(ld_block, coloc_group_id) |>
    dplyr::summarise(members = paste(sort(unique_study_id), collapse = ","), .groups = "drop")
  return(members)
}

pair_keys <- function(pairs) {
  return(sort(paste(pairs$unique_study_id_a, pairs$unique_study_id_b)))
}

test_that("worker compile: each compared upload gets its own view, scoped to blocks shared with the worker", {
  local_worker_compile()
  write_compare_scenario()

  results <- compile_results(worker_gwas_info(c("upload_1", "upload_2")))
  updates <- results$compare_updates
  expect_equal(vapply(updates, function(update) update$guid, character(1)), c("upload_1", "upload_2"))
  upload_1 <- updates[[1]]
  upload_2 <- updates[[2]]

  # A block where only the compare upload has a signal is not replaced; one where it has no group still is
  expect_setequal(as.character(upload_1$ld_blocks), c(block_shared, block_compare_no_group))
  expect_equal(as.character(upload_2$ld_blocks), block_shared)

  u1 <- uid("upload_1", block_shared)
  u1_2 <- uid("upload_1", block_shared, 2)
  u2 <- uid("upload_2", block_shared)
  u3 <- uid("upload_3", block_shared)
  ext_x <- uid("ext_x", block_shared)
  ext_y <- uid("ext_y", block_shared)
  u3_no_group <- uid("upload_3", block_compare_no_group)
  ext_w <- uid("ext_w", block_compare_no_group)
  shared_group <- paste(sort(c(u3, u1, u2, ext_x)), collapse = ",")

  own_groups <- group_members(results$coloc_clustered_results)
  upload_1_groups <- group_members(upload_1$coloc_groups)
  upload_2_groups <- group_members(upload_2$coloc_groups)
  expect_setequal(own_groups$members, c(shared_group, paste(sort(c(u3_no_group, ext_w)), collapse = ",")))
  expect_setequal(upload_1_groups$members, c(shared_group, paste(sort(c(u1_2, ext_y)), collapse = ",")))
  expect_equal(upload_2_groups$members, shared_group)
  expect_false(any(upload_1$coloc_groups$ld_block == block_compare_only))

  # Pairs: only ones involving that upload, in scope, not ignored, above the H4 floor, and without duplicates
  expect_equal(
    pair_keys(results$coloc_pairwise_results),
    sort(c(paste(u3, u1), paste(u3, u2), paste(u3, ext_x), paste(u3_no_group, ext_w)))
  )
  expect_equal(
    pair_keys(upload_1$coloc_pairs),
    sort(c(paste(u3, u1), paste(u1, u2), paste(u1, ext_x), paste(u1_2, ext_y)))
  )
  expect_equal(pair_keys(upload_2$coloc_pairs), sort(c(paste(u3, u2), paste(u1, u2), paste(u2, ext_x))))
})

test_that("worker compile: compare view associations are flipped onto the non-reference allele", {
  local_worker_compile()
  write_compare_scenario()

  results <- compile_results(worker_gwas_info(c("upload_1", "upload_2")))
  associations <- results$compare_updates[[1]]$associations

  expect_setequal(
    unique(associations$study_name[associations$snp == flipped_snp]),
    c("upload_3", "upload_1", "upload_2", "ext_x")
  )
  flipped_row <- associations[associations$snp == flipped_snp & associations$study_name == "upload_2", ]
  expect_equal(flipped_row$beta, -0.1, tolerance = 1e-9)
  expect_equal(flipped_row$eaf, 0.7, tolerance = 1e-9)
  plain_row <- associations[associations$snp == plain_snp & associations$study_name == "ext_y", ]
  expect_equal(plain_row$beta, 0.1, tolerance = 1e-9)
  expect_equal(plain_row$eaf, 0.3, tolerance = 1e-9)
})

test_that("worker compile: compiled_compare_updates.json keeps ld_blocks as arrays, and is empty with no compares", {
  local_worker_compile()
  write_compare_scenario()

  compile_results(worker_gwas_info(c("upload_1", "upload_2")))
  compare_file <- file.path(extracted_study_dir, "compiled_compare_updates.json")
  updates <- jsonlite::fromJSON(compare_file, simplifyVector = FALSE)
  expect_length(updates, 2)
  expect_true(is.list(updates[[2]]$ld_blocks))
  expect_equal(unlist(updates[[2]]$ld_blocks), block_shared)

  with_compares <- vroom::vroom(
    file.path(extracted_study_dir, "compiled_coloc_clustered_results.tsv"),
    show_col_types = FALSE
  )
  results <- compile_results(worker_gwas_info(NULL))
  expect_length(results$compare_updates, 0)
  expect_equal(trimws(paste(readLines(compare_file), collapse = "")), "[]")

  # The worker's own view doesn't depend on which uploads it is compared with
  without_compares <- vroom::vroom(
    file.path(extracted_study_dir, "compiled_coloc_clustered_results.tsv"),
    show_col_types = FALSE
  )
  expect_equal(without_compares, with_compares)
})

rare_snp <- "1:5000_A_G"
unannotated_rare_snp <- "1:6000_C_T"

#' block_shared has two rare result groups: the worker's rare half, upload_1's rare half and GP map study ext_r at
#' rare_snp (annotated and flipped), and the worker and ext_s at unannotated_rare_snp
write_rare_scenario <- function() {
  vep_file <- file.path(variant_annotation_dir, "vep_annotations_hg38.tsv.gz")
  vep <- read_tsv(vep_file)
  vroom::vroom_write(
    dplyr::bind_rows(vep, data.frame(snp = rare_snp, rsid = "rs3", display_snp = NA, flipped = TRUE)),
    vep_file
  )

  upload_rare_file <- file.path(extracted_study_dir, "rare", "standardised", "EUR_1_5000.tsv.gz")
  dir.create(dirname(upload_rare_file), recursive = TRUE, showWarnings = FALSE)
  vroom::vroom_write(
    data.frame(SNP = c(rare_snp, unannotated_rare_snp), BETA = 0.2, SE = 0.05, P = 1e-6, EAF = 0.002),
    upload_rare_file
  )

  gp_map_paths <- main_pipeline_ld_block_file_paths(block_shared)
  dir.create(gp_map_paths$ld_block_data, recursive = TRUE, showWarnings = FALSE)
  withr::defer(unlink(gp_map_paths$rare_significant_variants), envir = parent.frame())
  vroom::vroom_write(
    data.frame(
      study = c("ext_r", "ext_r", "ext_s"),
      unique_study_id = c("ext_r_EUR_1_5000", "ext_r_EUR_1_7000", "ext_s_EUR_1_6000"),
      SNP = c(rare_snp, "1:7000_A_C", unannotated_rare_snp),
      BP = c(5000, 7000, 6000),
      P = 1e-5,
      BETA = 0.3,
      SE = 0.05,
      EAF = 0.004,
      GENE = "GENE1"
    ),
    gp_map_paths$rare_significant_variants
  )

  rare_ids <- function(studies, snp) {
    bp_alleles <- gsub("_", "-", sub("^[0-9]+:", "", snp))
    return(paste(paste0(studies, "_EUR_1_", bp_alleles), collapse = ", "))
  }
  vroom::vroom_write(
    data.frame(
      traits = c(
        rare_ids(c("upload_3-rare", "ext_r", "upload_1-rare"), rare_snp),
        rare_ids(c("upload_3-rare", "ext_s"), unannotated_rare_snp)
      ),
      candidate_snp = c(rare_snp, unannotated_rare_snp),
      min_ps = c("1e-06, 1e-05, 2e-06", "1e-06, 1e-05"),
      genes = c("NA, GENE1, NA", "NA, GENE1"),
      ld_block = block_shared,
      files = c(
        paste(upload_rare_file, "NA", "/other/upload_1/rare/standardised/EUR_1_5000.tsv.gz", sep = ", "),
        paste(upload_rare_file, "NA", sep = ", ")
      )
    ),
    ld_block_file_paths(block_shared)$compare_rare_results
  )
  return(invisible(NULL))
}

test_that("worker compile: rare results at annotated variants, with their extractions, associations and compares", {
  local_worker_compile()
  write_compare_scenario()
  write_rare_scenario()

  results <- compile_results(worker_gwas_info(c("upload_1", "upload_2")))
  rare_results <- results$rare_results
  expect_equal(unique(rare_results$snp), rare_snp)
  expect_setequal(rare_results$study, c("upload_3-rare", "ext_r", "upload_1-rare"))
  expect_equal(length(unique(rare_results$rare_result_group_id)), 1)
  expect_equal(rare_results$gene[rare_results$study == "ext_r"], "GENE1")
  compiled_rare_results <- read_tsv(file.path(extracted_study_dir, "compiled_rare_results.tsv"))
  expect_equal(nrow(compiled_rare_results), 3)

  rare_extraction <- dplyr::filter(results$study_extractions, study == "upload_3-rare")
  expect_equal(rare_extraction$unique_study_id, "upload_3-rare_EUR_1_5000-A-G")
  expect_equal(rare_extraction$snp, rare_snp)
  expect_equal(rare_extraction$bp, 5000)
  expect_equal(rare_extraction$ld_block, block_shared)
  expect_true("upload_3" %in% results$study_extractions$study)

  # effects are flipped onto the non-reference allele; compared uploads' rare halves get no associations
  associations <- dplyr::filter(results$associations, snp == rare_snp)
  expect_setequal(associations$study_name, c("upload_3-rare", "ext_r"))
  upload_row <- associations[associations$study_name == "upload_3-rare", ]
  expect_equal(upload_row$beta, -0.2, tolerance = 1e-9)
  expect_equal(upload_row$eaf, 0.998, tolerance = 1e-9)
  expect_false(upload_row$imputed)
  gp_map_row <- associations[associations$study_name == "ext_r", ]
  expect_equal(gp_map_row$beta, -0.3, tolerance = 1e-9)
  expect_equal(gp_map_row$p, 1e-5)
  expect_false(any(results$associations$snp == unannotated_rare_snp))

  upload_1 <- results$compare_updates[[1]]
  upload_2 <- results$compare_updates[[2]]
  expect_setequal(upload_1$rare_results$study, c("upload_3-rare", "ext_r", "upload_1-rare"))
  expect_equal(nrow(upload_2$rare_results), 0)

  # upload_1's own run may not have stored this extraction, so it is sent for upload_1 and not as the worker's own
  expect_equal(upload_1$study_extractions$unique_study_id, "upload_1-rare_EUR_1_5000-A-G")
  expect_equal(upload_1$study_extractions$snp, rare_snp)
  expect_equal(upload_1$study_extractions$file, "/other/upload_1/rare/standardised/EUR_1_5000.tsv.gz")
  expect_equal(nrow(upload_2$study_extractions), 0)
  expect_false("upload_1-rare" %in% results$study_extractions$study)
})
