# annotate_new_variants.R runs against its own DATA_DIR, with a fake `vep` on PATH that saves the VEP input it was
# given and returns real VEP 112 output lines (from the December 2026 spike), so no real VEP runs

canned_vep_output <- c(
  "## ENSEMBL VARIANT EFFECT PREDICTOR v112.0",
  "## Output produced at 2026-12-17 11:18:06",
  "## Using cache in /data/variant_annotation/homo_sapiens/112_GRCh38",
  paste(
    "#Uploaded_variation", "Location", "Allele", "Gene", "Feature", "Feature_type", "Consequence", "cDNA_position",
    "CDS_position", "Protein_position", "Amino_acids", "Codons", "Existing_variation", "Extra",
    sep = "\t"
  ),
  paste(
    "5:17366380_G_GC", "5:17366380-17366381", "C", "ENSG00000249199", "ENST00000653016", "Transcript",
    "downstream_gene_variant", "-", "-", "-", "-", "-", "rs76737742",
    "REF_ALLELE=-;IMPACT=MODIFIER;DISTANCE=1207;STRAND=-1;BIOTYPE=lncRNA;CANONICAL=YES",
    sep = "\t"
  ),
  paste(
    "5:17366380_G_GC", "5:17366381", "-", "ENSG00000249199", "ENST00000653016", "Transcript",
    "downstream_gene_variant", "-", "-", "-", "-", "-", "rs76737742",
    paste0(
      "REF_ALLELE=C;IMPACT=MODIFIER;DISTANCE=1207;STRAND=-1;BIOTYPE=lncRNA;CANONICAL=YES;",
      "AF=0.3766;AFR_AF=0.3525;AMR_AF=0.2435;EAS_AF=0.3641;EUR_AF=0.3807;SAS_AF=0.5123"
    ),
    sep = "\t"
  ),
  paste(
    "3:43392268_T_TC", "3:43392268-43392269", "C", "ENSG00000160746", "ENST00000292246", "Transcript",
    "intron_variant", "-", "-", "-", "-", "-", "rs75089248",
    paste0(
      "REF_ALLELE=-;IMPACT=MODIFIER;STRAND=-1;SYMBOL=ANO10;SYMBOL_SOURCE=HGNC;HGNC_ID=HGNC:25519;",
      "BIOTYPE=protein_coding;CANONICAL=YES;MANE_SELECT=NM_018075.5;ENSP=ENSP00000292246;AF=0.5551;AFR_AF=0.3812;",
      "AMR_AF=0.4712;EAS_AF=0.754;EUR_AF=0.5388;SAS_AF=0.6616"
    ),
    sep = "\t"
  ),
  paste(
    "3:43392268_T_TC", "3:43392269", "-", "ENSG00000160746", "ENST00000292246", "Transcript",
    "intron_variant", "-", "-", "-", "-", "-", "-",
    paste0(
      "REF_ALLELE=C;IMPACT=MODIFIER;STRAND=-1;SYMBOL=ANO10;SYMBOL_SOURCE=HGNC;HGNC_ID=HGNC:25519;",
      "BIOTYPE=protein_coding;CANONICAL=YES;MANE_SELECT=NM_018075.5;ENSP=ENSP00000292246"
    ),
    sep = "\t"
  ),
  paste(
    "16:80499608_C_G", "16:80499608", "G", "ENSG00000259867", "ENST00000668341", "Transcript",
    "intron_variant,non_coding_transcript_variant", "-", "-", "-", "-", "-", "rs148020711",
    paste0(
      "REF_ALLELE=C;IMPACT=MODIFIER;STRAND=-1;SYMBOL=DYNLRB2-AS1;SYMBOL_SOURCE=HGNC;HGNC_ID=HGNC:55405;",
      "BIOTYPE=lncRNA;CANONICAL=YES;AF=0.0136;AFR_AF=0.003;AMR_AF=0.0159;EAS_AF=0;EUR_AF=0.0239;SAS_AF=0.0297"
    ),
    sep = "\t"
  ),
  paste(
    "3:190630608_C_T", "3:190630608", "T", "ENSG00000196083", "ENST00000447382", "Transcript",
    "intron_variant", "-", "-", "-", "-", "-", "rs9865681",
    paste0(
      "REF_ALLELE=C;IMPACT=MODIFIER;STRAND=1;SYMBOL=IL1RAP;SYMBOL_SOURCE=HGNC;HGNC_ID=HGNC:5995;",
      "BIOTYPE=protein_coding;CANONICAL=YES;MANE_SELECT=NM_002182.4;ENSP=ENSP00000390541;AF=0.0425;AFR_AF=0.1203;",
      "AMR_AF=0.0375;EAS_AF=0;EUR_AF=0.0249;SAS_AF=0.0031"
    ),
    sep = "\t"
  )
)

#' A DATA_DIR holding the first 2 rows of the unit VEP file, a results dir, and a fake vep script
local_annotation_run <- function(study_extraction_snps, rare_result_snps, coloc_snps, env = parent.frame()) {
  annotate_dir <- withr::local_tempdir(.local_envir = env)
  annotate_data_dir <- file.path(annotate_dir, "data")
  annotation_dir <- file.path(annotate_data_dir, "variant_annotation")
  annotate_results_dir <- file.path(annotate_dir, "results")
  fake_vep_dir <- file.path(annotate_dir, "fake_vep")
  metadata_dir <- file.path(annotate_data_dir, "pipeline_metadata")
  for (dir in c(annotation_dir, metadata_dir, annotate_results_dir, fake_vep_dir)) {
    dir.create(dir, recursive = TRUE)
  }

  existing <- read_tsv(file.path(variant_annotation_dir, "vep_annotations_hg38.tsv.gz"), n_max = 2)
  vroom::vroom_write(existing, file.path(annotation_dir, "vep_annotations_hg38.tsv.gz"))

  results_file <- function(name) {
    return(file.path(annotate_results_dir, paste0(name, ".tsv.gz")))
  }
  vroom::vroom_write(data.frame(snp = study_extraction_snps), results_file("study_extractions"))
  vroom::vroom_write(data.frame(candidate_snp = rare_result_snps), results_file("rare_results"))
  vroom::vroom_write(data.frame(snp = coloc_snps), results_file("coloc_clustered_results"))

  writeLines(canned_vep_output, file.path(fake_vep_dir, "canned_output.txt"))
  fake_vep <- file.path(fake_vep_dir, "vep")
  writeLines(c(
    "#!/bin/bash",
    "while [ $# -gt 0 ]; do",
    "  case \"$1\" in",
    "    -i) input=\"$2\"; shift 2;;",
    "    -o) output=\"$2\"; shift 2;;",
    "    *) shift;;",
    "  esac",
    "done",
    "cp \"$input\" \"$FAKE_VEP_DIR/vep_input.txt\"",
    "cp \"$FAKE_VEP_DIR/canned_output.txt\" \"$output\""
  ), fake_vep)
  Sys.chmod(fake_vep, "0755")

  withr::local_envvar(
    DATA_DIR = paste0(annotate_data_dir, "/"),
    FAKE_VEP_DIR = fake_vep_dir,
    PATH = paste(fake_vep_dir, Sys.getenv("PATH"), sep = ":"),
    .local_envir = env
  )
  return(list(
    existing = existing,
    annotation_file = file.path(annotation_dir, "vep_annotations_hg38.tsv.gz"),
    previous_file = file.path(annotation_dir, "vep_annotations_hg38_previous.tsv.gz"),
    results_dir = annotate_results_dir,
    metadata_dir = metadata_dir,
    vep_input_file = file.path(fake_vep_dir, "vep_input.txt"),
    completed_output_file = file.path(annotate_dir, "variant_annotation_complete")
  ))
}

run_annotate <- function(run) {
  return(run_step(
    "annotate_new_variants.R",
    "--results_dir", run$results_dir,
    "--completed_output_file", run$completed_output_file
  ))
}

test_that("annotate: new SNPs are annotated in both orientations, and appended to the VEP file", {
  run <- local_annotation_run(
    study_extraction_snps = character(0),
    rare_result_snps = c("5:17366380_G_GC", " 3:43392268_T_TC"),
    coloc_snps = c("3:190630608_C_T", "7:1000_A_C")
  )
  existing_snp <- run$existing$snp[1]
  vroom::vroom_write(
    data.frame(snp = c("16:80499608_C_G", "1:1000_D_I", existing_snp, NA)),
    file.path(run$results_dir, "study_extractions.tsv.gz")
  )

  result <- run_annotate(run)
  expect_step_succeeded(result, run$completed_output_file)

  # both orientations of every plain SNP, with indels coded as VEP expects; D/I codes and known SNPs aren't sent
  vep_input <- readLines(run$vep_input_file)
  expect_length(vep_input, 10)
  expect_true(all(c(
    "16 80499608 80499608 C/G + 16:80499608_C_G",
    "16 80499608 80499608 G/C + 16:80499608_C_G",
    "5 17366381 17366380 -/C + 5:17366380_G_GC",
    "5 17366381 17366381 C/- + 5:17366380_G_GC",
    "3 43392269 43392268 -/C + 3:43392268_T_TC",
    "3 43392269 43392269 C/- + 3:43392268_T_TC"
  ) %in% vep_input))
  expect_false(any(grepl("1:1000_D_I", vep_input)))
  expect_false(any(grepl(existing_snp, vep_input, fixed = TRUE)))

  annotations <- read_tsv(run$annotation_file, col_types = vroom::cols(.default = "c"))
  expect_equal(colnames(annotations), colnames(run$existing))
  expect_equal(nrow(annotations), 6)
  expect_equal(nrow(read_tsv(run$previous_file)), 2)

  # an indel keeps the orientation that matches a known variant's alleles (a 1000 Genomes AF)
  deletion <- annotations[annotations$snp == "5:17366380_G_GC", ]
  expect_equal(deletion$ref_allele, "C")
  expect_equal(deletion$all_af, "0.3766")
  insertion <- annotations[annotations$snp == "3:43392268_T_TC", ]
  expect_equal(insertion$ref_allele, "-")
  expect_equal(insertion$rsid, "rs75089248")
  snv <- annotations[annotations$snp == "16:80499608_C_G", ]
  expect_equal(snv$flipped, "TRUE")
  expect_equal(snv$ea, "G")
  expect_equal(snv$display_snp, "16:80499608 C/G")
  expect_equal(snv$symbol, "DYNLRB2-AS1")

  log_file <- list.files(run$metadata_dir, pattern = "^annotate_new_variants_log_", full.names = TRUE)
  expect_length(log_file, 1)
  status_log <- read_tsv(log_file)
  expect_equal(
    status_log$status[match(
      c("16:80499608_C_G", "5:17366380_G_GC", "3:43392268_T_TC", "3:190630608_C_T", "7:1000_A_C", "1:1000_D_I"),
      status_log$snp
    )],
    c(
      "annotated", "annotated (both orientations passed)", "annotated (both orientations passed)", "annotated",
      "skipped by VEP", "not attempted"
    )
  )
  expect_false(existing_snp %in% status_log$snp)
})

test_that("annotate: with every compiled SNP already annotated, VEP isn't run and the VEP file is untouched", {
  run <- local_annotation_run(study_extraction_snps = character(0), rare_result_snps = character(0), coloc_snps = NA)
  vroom::vroom_write(data.frame(snp = run$existing$snp), file.path(run$results_dir, "study_extractions.tsv.gz"))
  vroom::vroom_write(data.frame(), file.path(run$results_dir, "rare_results.tsv.gz"))
  before <- tools::md5sum(run$annotation_file)

  result <- run_annotate(run)
  expect_step_succeeded(result, run$completed_output_file)
  expect_false(file.exists(run$vep_input_file))
  expect_equal(tools::md5sum(run$annotation_file), before)
  expect_false(file.exists(run$previous_file))
  expect_length(list.files(run$metadata_dir, pattern = "^annotate_new_variants_log_"), 0)
})

test_that("annotate: a new SNP whose display_snp is already in the VEP file stops the step", {
  run <- local_annotation_run(study_extraction_snps = "16:80499608_C_G", rare_result_snps = NA, coloc_snps = NA)
  existing <- run$existing
  existing$display_snp[1] <- "16:80499608 C/G"
  vroom::vroom_write(existing, run$annotation_file)
  before <- tools::md5sum(run$annotation_file)

  result <- run_annotate(run)
  expect_step_failed(result, run$completed_output_file, error_pattern = "duplicate snp or display_snp")
  expect_equal(tools::md5sum(run$annotation_file), before)
})
