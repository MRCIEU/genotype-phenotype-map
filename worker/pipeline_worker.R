setwd("pipeline_steps")
source("../worker/redis_client.R")
source("../worker/compile_pipeline_results.R")
source("constants.R")
source("gwas_calculations.R")
source("common_extraction_functions.R")

library(futile.logger)

log_dir <- file.path(data_dir, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(log_dir, paste0("pipeline_worker_", format(Sys.time(), "%Y%m"), ".log"))

flog.appender(appender.tee(log_file))
flog.threshold(INFO)

parser <- argparser::arg_parser("Pipeline worker")
parser <- argparser::add_argument(
  parser,
  "--custom_message_file",
  help = "Custom message to process (if testing)",
  type = "character",
  default = NULL
)
args <- argparser::parse_args(parser)
parallel_block_processing <- as.numeric(Sys.getenv("PIPELINE_PARALLEL_BLOCK_PROCESSING", "6"))
memory_intensive_parallel_block_processing <- as.numeric(
  Sys.getenv("PIPELINE_MEMORY_INTENSIVE_PARALLEL_BLOCK_PROCESSING", "2")
)

if (!is_test_run) {
  tryCatch(
    {
      redis_conn <- connect_to_redis()
    },
    error = function(e) {
      flog.error(paste("Critical: Failed to establish Redis connection. Exiting. Error:", e$message))
      q(status = 1, save = "no")
    }
  )
} else {
  flog.appender(appender.console())
  redis_conn <- list(
    BRPOP = function(queue, timeout = 0.1) {
      if (queue == delete_gwas_queue) {
        return(NULL)
      }
      raw_payload <- paste(readLines(args$custom_message_file, warn = FALSE), collapse = "\n")
      parsed_payload <- tryCatch(jsonlite::fromJSON(raw_payload), error = function(e) NULL)
      if (!is.character(parsed_payload) || length(parsed_payload) < 2) {
        return(if (queue == process_gwas) list(process_gwas, raw_payload) else NULL)
      }
      file_queue_name <- parsed_payload[[1]]
      payload <- parsed_payload[[2]]
      if (queue == file_queue_name) {
        return(list(queue, payload))
      }
      return(NULL)
    },
    LPUSH = function(queue, message) {
      return(1)
    },
    LREM = function(queue, count, element) {
      return(0)
    }
  )
}

main <- function() {
  flog.info("Starting pipeline worker")

  while (TRUE) {
    gwas_info <- NULL

    # If the stop_processing file exists, hang forever
    stop_processing_file <- file.exists(glue::glue("{data_dir}/stop_processing"))
    if (stop_processing_file) {
      flog.info("Stop processing file found, hanging forever")
      system("tail -f /dev/null", wait = T)
    }

    if (!exists("redis_conn") || is.null(redis_conn)) {
      flog.error("Critical: redis_conn is not available. Exiting main loop.")
      break
    }

    tryCatch(
      {
        print("Getting delete message")
        delete_message <- get_from_delete_queue(redis_conn)
        print(delete_message)

        if (!is.null(delete_message)) {
          delete_info <- jsonlite::fromJSON(delete_message[[2]])
          flog.info(paste(delete_info$guid, "Received new message from delete queue"))
          delete_gwas(delete_info$guid)
          next
        }
        print("Getting process message")
        redis_message <- get_from_in_progress_queue(redis_conn)
        if (is.null(redis_message)) {
          redis_message <- get_from_process_queue(redis_conn)
        }
        print(redis_message)

        if (!is.null(redis_message)) {
          payload <- redis_message[[2]]
          add_to_in_progress_queue(redis_conn, payload)
          tryCatch(
            {
              flog.info(paste("Processing message with payload: ", payload))
              gwas_info <- jsonlite::fromJSON(payload)
              flog.info(paste(gwas_info$metadata$guid, "Received new message from queue"))

              processed <- process_message(gwas_info, payload)

              if (!is.null(processed)) {
                flog.error(paste(gwas_info$metadata$guid, "Failed to process message"))

                message_and_error <- list(
                  original_message = payload,
                  error = processed,
                  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
                )
                send_to_dlq(redis_conn, jsonlite::toJSON(message_and_error, auto_unbox = TRUE))
              } else {
                flog.info(paste(gwas_info$metadata$guid, "Successfully processed message"))
              }
            },
            finally = {
              remove_from_in_progress_queue(redis_conn, payload)
            }
          )
        }
        Sys.sleep(5)
      },
      error = function(e) {
        if (!is.null(gwas_info)) {
          flog.error(paste(gwas_info$metadata$guid, "Error processing message:", e$message))
          if (!is.null(e$call)) {
            flog.error(paste(gwas_info$metadata$guid, "Error call:", deparse(e$call)))
          }
        } else {
          flog.error(paste("Error processing message: ", e$message))
        }

        error_call <- if (is.null(e$call)) "" else paste(deparse(e$call), collapse = " ")
        redis_error <- grepl("redis", paste(e$message, error_call), ignore.case = TRUE)
        if (redis_error && !is_test_run) {
          tryCatch(
            {
              flog.warn("Redis communication failed. Reconnecting before polling queues again.")
              redis_conn <<- connect_to_redis()
            },
            error = function(reconnect_error) {
              flog.error(paste("Failed to reconnect to Redis:", reconnect_error$message))
              return()
            }
          )
          Sys.sleep(5)
        }

        if (is_test_run) stop(e)
      }
    )
    if (is_test_run) break
  }
  return()
}

process_message <- function(original_gwas_info, original_payload = NULL) {
  return(tryCatch(
    {
      update_directories_for_worker(original_gwas_info$metadata$guid)

      if (dir.exists(extracted_study_dir)) {
        unlink(extracted_study_dir, recursive = TRUE)
        flog.info(paste(original_gwas_info$metadata$guid, "Cleaned up previous extracted_study_dir"))
      }
      if (dir.exists(ld_block_data_dir)) {
        unlink(ld_block_data_dir, recursive = TRUE)
        flog.info(paste(original_gwas_info$metadata$guid, "Cleaned up previous ld_block_data_dir"))
      }
      if (dir.exists(pipeline_metadata_dir)) {
        unlink(pipeline_metadata_dir, recursive = TRUE)
        flog.info(paste(original_gwas_info$metadata$guid, "Cleaned up previous pipeline_metadata_dir"))
      }

      dir.create(pipeline_metadata_dir, recursive = T, showWarnings = F)
      dir.create(extracted_study_dir, recursive = T, showWarnings = F)
      dir.create(ld_block_data_dir, recursive = T, showWarnings = F)

      if (!is_test_run) {
        # Upload the original metadata first so failed uploads can be rerun by the API
        original_metadata_file <- tempfile(fileext = ".json")
        jsonlite::write_json(original_gwas_info$metadata, original_metadata_file, auto_unbox = TRUE, pretty = TRUE)
        upload_metadata_cmd <- paste(
          "oci os object put",
          "--auth", "instance_principal",
          "--bucket-name", shQuote(oracle_bucket_name),
          "--name", shQuote(glue::glue("gwas_upload/{original_gwas_info$metadata$guid}/study_metadata.json")),
          "--file", shQuote(original_metadata_file),
          "--force"
        )
        upload_metadata_status <- system(upload_metadata_cmd, wait = TRUE)
        unlink(original_metadata_file)
        if (upload_metadata_status != 0) {
          stop(paste(original_gwas_info$metadata$guid, "Failed to upload study_metadata.json to Oracle bucket"))
        }
      }

      gwas_data <- get_gwas_data_from_oracle(original_gwas_info)
      gwas_info <- gwas_data$gwas_info
      gwas <- gwas_data$gwas

      create_study_metadata_files(gwas_info)
      verification_result <- verify_gwas_data(gwas_info, gwas)
      if (!verification_result$valid) {
        flog.error(paste(gwas_info$metadata$guid, verification_result$error))
        err <- paste("Caught error: ", verification_result$error)
        send_update_gwas_upload(gwas_info, FALSE, err)
        return(err)
      }
      gwas <- verification_result$gwas
      gwas_original_columns <- verification_result$gwas_original_columns
      # An upload with EAF is also processed as its rare half, {guid}-rare
      include_rare <- "EAF" %in% colnames(gwas) && !all(is.na(gwas$EAF))
      if (!is.null(verification_result$n_removed) && verification_result$n_removed > 0) {
        flog.info(paste(
          gwas_info$metadata$guid,
          verification_result$removed_message
        ))
      }

      if (!"EAF" %in% colnames(gwas)) {
        gwas_original_columns$EAF <- NA
        flog.info(paste(
          gwas_info$metadata$guid,
          "Added EAF column (NA) for LD panel fill-in during standardisation"
        ))
      }

      write_path <- gwas_summary_writable_path(gwas_info$metadata$file_location)
      vroom::vroom_write(gwas_original_columns, write_path)
      if (write_path != gwas_info$metadata$file_location) {
        gwas_info$metadata$file_location <- write_path
        gwas_info$file_location <- write_path
        flog.info(paste(
          gwas_info$metadata$guid,
          "Wrote summary stats for extraction (original column names; .zip unpacked to TSV):",
          write_path
        ))
      } else {
        flog.info(paste(
          gwas_info$metadata$guid,
          "Wrote filtered summary stats for extraction (original column names):",
          write_path
        ))
      }

      create_study_metadata_files(gwas_info, include_rare)

      flog.info(paste(gwas_info$metadata$guid, "Extracting regions"))
      extract_regions <- glue::glue(
        "Rscript extract_regions_from_summary_stats.R",
        " --worker_guid {gwas_info$metadata$guid} 2>&1"
      )
      output <- system(extract_regions, wait = T, intern = T)
      extracted_snps_files <- glue::glue("{extracted_study_dir}/extracted_snps.tsv")
      check_pipeline_step_complete(extracted_snps_files, "extracted_snps.tsv", output)

      if (include_rare) {
        flog.info(paste(gwas_info$metadata$guid, "Extracting rare regions"))
        extract_rare_regions <- glue::glue(
          "Rscript extract_regions_from_summary_stats.R",
          " --worker_guid {gwas_info$metadata$guid} --rare_half 2>&1"
        )
        output <- system(extract_rare_regions, wait = T, intern = T)
        rare_extracted_snps_file <- glue::glue("{extracted_study_dir}rare/extracted_snps.tsv")
        check_pipeline_step_complete(rare_extracted_snps_file, "rare/extracted_snps.tsv", output)
        extracted_snps_files <- c(extracted_snps_files, rare_extracted_snps_file)
      }

      if (all(file.info(extracted_snps_files)$size == 0)) {
        flog.error(paste(gwas_info$metadata$guid, "No regions extracted"))
        stop(paste(
          "Caught error: No regions extracted from GWAS,",
          "please ensure the p-value threshold is set correctly"
        ))
      }

      flog.info(paste(gwas_info$metadata$guid, "Organising LD blocks"))
      ld_blocks_to_colocalise_file <- pipeline_metadata_file_paths()$updated_ld_blocks
      organise_ld_blocks <- glue::glue(
        "Rscript organise_extracted_regions_into_ld_blocks.R",
        " --output_file {ld_blocks_to_colocalise_file}",
        " --worker_guid {gwas_info$metadata$guid} 2>&1"
      )
      output <- system(organise_ld_blocks, wait = T, intern = T)
      check_pipeline_step_complete(
        ld_blocks_to_colocalise_file,
        basename(ld_blocks_to_colocalise_file),
        output
      )

      # cleaning up memory, so it utilises less in the parallel processes
      rm(gwas, gwas_original_columns, gwas_data)
      gc()

      ld_blocks_to_colocalise <- vroom::vroom(ld_blocks_to_colocalise_file, show_col_types = F)
      memory_intensive_blocks <- identify_memory_intensive_blocks(
        ld_blocks_to_colocalise$ld_block,
        guid = gwas_info$metadata$guid
      )

      blocks_parallel <- ld_blocks_to_colocalise$ld_block[
        !ld_blocks_to_colocalise$ld_block %in% memory_intensive_blocks
      ]
      blocks_memory_intensive <- ld_blocks_to_colocalise$ld_block[
        ld_blocks_to_colocalise$ld_block %in% memory_intensive_blocks
      ]

      flog.info(paste(
        gwas_info$metadata$guid,
        "Processing",
        length(blocks_memory_intensive),
        "memory-intensive blocks sequentially"
      ))
      processed_blocks_memory_intensive <- parallel::mclapply(
        blocks_memory_intensive,
        mc.cores = memory_intensive_parallel_block_processing,
        mc.preschedule = FALSE,
        function(block) {
          return(process_single_block(block, gwas_info))
        }
      )
      gc()

      flog.info(paste(gwas_info$metadata$guid, "Processing", length(blocks_parallel), "blocks in parallel"))
      processed_blocks_parallel <- parallel::mclapply(
        blocks_parallel,
        mc.cores = parallel_block_processing,
        mc.preschedule = FALSE,
        function(block) {
          return(process_single_block(block, gwas_info))
        }
      )
      processed_blocks <- c(processed_blocks_memory_intensive, processed_blocks_parallel)

      successful_block_names <- unlist(processed_blocks[!sapply(processed_blocks, is.null)])
      failed_blocks <- setdiff(ld_blocks_to_colocalise$ld_block, successful_block_names)

      if (length(failed_blocks) > 0) {
        flog.error(paste(gwas_info$metadata$guid, "Failed blocks:", paste(failed_blocks, collapse = ", ")))
        stop(paste(gwas_info$metadata$guid, "Failed to process all blocks"))
      }

      gc()
      flog.info(paste(gwas_info$metadata$guid, "Compiling results"))
      results <- compile_results(gwas_info)

      if (!is_test_run) {
        flog.info(paste(gwas_info$metadata$guid, "Uploading results"))
        upload_results(results, gwas_info)
        send_update_gwas_upload(
          gwas_info,
          TRUE,
          NULL,
          results,
          message = verification_result$removed_message
        )
      }
    },
    error = function(e) {
      error_msg <- conditionMessage(e)
      guid <- original_gwas_info$metadata$guid

      flog.error(paste(guid, "Error processing message:", error_msg))
      flog.error(paste(guid, "Error class:", class(e)[1]))
      if (!is.null(e$call)) {
        flog.error(paste(guid, "Error call:", deparse(e$call)))
      }

      message_and_error <- list(
        original_message = original_payload,
        error = error_msg,
        timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
      )

      send_to_dlq(redis_conn, jsonlite::toJSON(message_and_error, auto_unbox = TRUE))
      send_update_gwas_upload(original_gwas_info, FALSE, error_msg)

      return(error_msg)
    }
  ))
}


verify_gwas_data <- function(gwas_info, gwas) {
  gwas_info$metadata$column_names <- Filter(\(column) {
    return(
      !is.null(column) && length(column) > 0 && (is.character(column) && nchar(column) > 0 || !is.character(column))
    )
  }, gwas_info$metadata$column_names)

  gwas_original_columns <- gwas
  gwas <- change_column_names(gwas, gwas_info$metadata$column_names)
  mandatory_columns <- c("CHR", "BP", "P", "EA", "OA")

  has_beta <- all(beta_columns %in% colnames(gwas))
  has_or <- all(or_columns %in% colnames(gwas))

  if (!has_beta && !has_or) {
    return(list(valid = FALSE, error = "Must have either BETA and SE columns or OR, OR_LB and OR_UB columns"))
  }

  if (has_beta && has_or) {
    return(list(valid = FALSE, error = "Cannot have both BETA/SE and OR/OR_LB/OR_UB columns"))
  }

  if (has_or) {
    mandatory_columns <- c(mandatory_columns, or_columns)
  } else {
    mandatory_columns <- c(mandatory_columns, beta_columns)
  }
  missing_columns <- mandatory_columns[!mandatory_columns %in% colnames(gwas)]

  if (length(missing_columns) > 0) {
    return(list(valid = FALSE, error = paste("Missing mandatory columns:", paste(missing_columns, collapse = ", "))))
  }

  n_before <- nrow(gwas)

  drop <- is.na(gwas$CHR) | is.na(gwas$BP) | is.na(gwas$P) | (!is.na(gwas$P) & (gwas$P < 0 | gwas$P > 1))
  drop <- drop | is.na(gwas$EA) | gwas$EA == "" | is.na(gwas$OA) | gwas$OA == ""

  if (has_beta) {
    drop <- drop | is.na(gwas$BETA) | gwas$BETA == Inf | gwas$BETA == -Inf
    drop <- drop | is.na(gwas$SE) | (!is.na(gwas$SE) & gwas$SE < 0)
  }

  if ("EAF" %in% colnames(gwas)) {
    drop <- drop | (!is.na(gwas$EAF) & (gwas$EAF < 0 | gwas$EAF > 1))
    # Mixed NA / non-NA EAF is invalid for downstream — drop NA-EAF rows
    if (!all(is.na(gwas$EAF)) && any(is.na(gwas$EAF))) {
      drop <- drop | is.na(gwas$EAF)
    }
  }

  gwas <- gwas[!drop, , drop = FALSE]
  gwas_original_columns <- gwas_original_columns[!drop, , drop = FALSE]
  n_removed <- n_before - nrow(gwas)

  if (nrow(gwas) == 0) {
    err_detail <- paste(
      c(
        "CHR, BP, EA, OA, and P-value",
        if (has_beta) "SE",
        if ("EAF" %in% colnames(gwas)) "EAF"
      ),
      collapse = ", "
    )
    return(list(
      valid = FALSE,
      error = paste0(
        "All ", n_before,
        " SNP rows were removed due to missing or invalid data (",
        err_detail, ")."
      ),
      gwas = gwas,
      gwas_original_columns = gwas_original_columns
    ))
  }

  removed_msg <- NULL
  if (n_removed > 0) {
    removed_msg <- paste0(n_removed, " rows were removed due to missing or invalid data")
  }

  return(list(
    valid = TRUE,
    error = NULL,
    gwas = gwas,
    gwas_original_columns = gwas_original_columns,
    n_removed = n_removed,
    removed_message = removed_msg
  ))
}

create_study_metadata_files <- function(gwas_info, include_rare = FALSE) {
  file.create(glue::glue("{extracted_study_dir}/study_metadata.json"))
  jsonlite::write_json(gwas_info$metadata,
    glue::glue("{extracted_study_dir}/study_metadata.json"),
    auto_unbox = TRUE,
    pretty = TRUE
  )

  # GPMap API 1.1.0 sends the study's variable_type; messages queued by earlier versions call it category.
  variable_type <- gwas_info$metadata$variable_type
  if (is.null(variable_type)) variable_type <- gwas_info$metadata$category
  if (is.null(variable_type) || !tolower(variable_type) %in% unlist(study_categories)) {
    stop(paste(gwas_info$metadata$guid, "has no valid variable_type:", deparse(variable_type)))
  }

  study_to_process <- data.frame(
    data_type = data_types$phenotype,
    data_format = gwas_info$metadata$file_type,
    source = "user",
    study_name = gwas_info$metadata$guid,
    trait = gwas_info$metadata$name,
    ancestry = gwas_info$metadata$ancestry,
    sample_size = gwas_info$metadata$sample_size,
    category = tolower(variable_type),
    study_location = gwas_info$metadata$file_location,
    extracted_location = extracted_study_dir,
    reference_build = gwas_info$metadata$reference_build,
    p_value_threshold = gwas_info$metadata$p_value_threshold,
    variant_type = variant_types$common,
    gene = NA,
    probe = NA,
    tissue = NA,
    coverage = coverage_types$dense
  )

  if (include_rare) {
    rare_study_dir <- glue::glue("{extracted_study_dir}rare/")
    dir.create(rare_study_dir, recursive = TRUE, showWarnings = FALSE)
    rare_metadata <- gwas_info$metadata
    rare_metadata$study_name <- paste0(gwas_info$metadata$guid, "-rare")
    rare_metadata$variant_type <- variant_types$rare_wgs
    jsonlite::write_json(rare_metadata,
      glue::glue("{rare_study_dir}study_metadata.json"),
      auto_unbox = TRUE,
      pretty = TRUE
    )

    rare_study_to_process <- study_to_process |>
      dplyr::mutate(
        study_name = rare_metadata$study_name,
        extracted_location = rare_study_dir,
        variant_type = variant_types$rare_wgs
      )
    study_to_process <- dplyr::bind_rows(study_to_process, rare_study_to_process)
  }
  studies_to_process_file <- pipeline_metadata_file_paths()$studies_to_process
  vroom::vroom_write(study_to_process, studies_to_process_file)
  return()
}

identify_memory_intensive_blocks <- function(blocks, threshold = 8000, guid = NA) {
  # Known OOM-prone blocks when coloc runs alongside other large blocks in the
  # 6-wide parallel pool (even when each is below the study-count threshold).
  # Ranked by main-pipeline coloc_pairwise size / unfinished in the e11d99e9 OOM window.
  hardcoded_memory_intensive_blocks <- c(
    "EUR/5/129539728-133682912",
    "EUR/5/96487028-97711949",
    "EUR/6/30425675-31282730",
    "EUR/5/153673287-157202743",
    "EUR/6/27258180-28904669",
    "EUR/6/41655647-43990869"
  )

  calculated <- c()

  for (block in blocks) {
    finemapped_file <- main_pipeline_ld_block_file_paths(block)$finemapped_studies

    if (!file.exists(finemapped_file)) next

    dt <- data.table::fread(finemapped_file, select = "min_p", nThread = 1, verbose = FALSE, showProgress = FALSE)
    dt <- dt[min_p < min_p_allowed_for_worker]
    num_studies <- nrow(dt)

    if (num_studies > threshold) calculated <- c(calculated, block)
  }

  hardcoded <- intersect(hardcoded_memory_intensive_blocks, blocks)
  memory_intensive_blocks <- unique(c(hardcoded, calculated))

  if (length(hardcoded) > 0) {
    flog.info(paste(
      guid,
      "Adding hardcoded memory-intensive blocks:",
      paste(hardcoded, collapse = ", ")
    ))
  }

  return(memory_intensive_blocks)
}

process_single_block <- function(block, gwas_info) {
  return(tryCatch(
    {
      start_time <- Sys.time()
      paths <- ld_block_file_paths(block)

      output_files <- list(
        standardised = paths$standardisation_complete,
        imputed = paths$imputation_complete,
        finemapped = paths$finemapping_complete,
        coloc = paths$coloc_complete,
        clustering = paths$clustering_complete,
        compare_rare = paths$compare_rare_complete
      )

      flog.info(paste(gwas_info$metadata$guid, "Standardising regions for block:", block))
      standardise_regions <- glue::glue(
        "Rscript standardise_studies_in_ld_block.R",
        " --ld_block {block} ",
        " --completed_output_file {output_files$standardised}",
        " --worker_guid {gwas_info$metadata$guid} 2>&1"
      )
      output <- system(standardise_regions, wait = T, intern = T)
      check_pipeline_step_complete(output_files$standardised, block, output)
      gc()

      gwas_upload_ids_to_compare <- gwas_info$metadata$compare_with_upload_guids
      if (is.null(gwas_upload_ids_to_compare)) gwas_upload_ids_to_compare <- character(0)
      gwas_upload_ids_to_compare <- as.character(unlist(gwas_upload_ids_to_compare))

      if (length(gwas_upload_ids_to_compare) > 0) {
        compare_val <- paste(gwas_upload_ids_to_compare, collapse = ",")
        compare_ids_arg <- glue::glue(' --gwas_upload_ids_to_compare {shQuote(compare_val, type = "sh")}')
      } else {
        compare_ids_arg <- ""
      }

      flog.info(paste(gwas_info$metadata$guid, "Comparing rare variants for block:", block))
      compare_rare_regions <- glue::glue(
        "Rscript compare_rare_studies_in_ld_block.R",
        " --ld_block {block} ",
        " --completed_output_file {output_files$compare_rare}",
        " --worker_guid {gwas_info$metadata$guid}",
        "{compare_ids_arg}",
        " 2>&1"
      )
      output <- system(compare_rare_regions, wait = T, intern = T)
      check_pipeline_step_complete(output_files$compare_rare, block, output)

      flog.info(paste(gwas_info$metadata$guid, "Imputing regions for block:", block))
      impute_regions <- glue::glue(
        "Rscript impute_studies_in_ld_block.R",
        " --ld_block {block} ",
        " --completed_output_file {output_files$imputed}",
        " --worker_guid {gwas_info$metadata$guid} 2>&1"
      )
      output <- system(impute_regions, wait = T, intern = T)
      check_pipeline_step_complete(output_files$imputed, block, output)
      gc()

      flog.info(paste(gwas_info$metadata$guid, "Finemapping regions for block:", block))
      finemap_regions <- glue::glue(
        "Rscript finemap_studies_in_ld_block.R",
        " --ld_block {block} ",
        " --completed_output_file {output_files$finemapped}",
        " --worker_guid {gwas_info$metadata$guid} 2>&1"
      )
      output <- system(finemap_regions, wait = T, intern = T)
      check_pipeline_step_complete(output_files$finemapped, block, output)
      gc()

      flog.info(paste(gwas_info$metadata$guid, "Colocalising regions for block:", block))
      coloc_regions <- glue::glue(
        "Rscript coloc_studies_in_ld_block.R",
        " --ld_block {block} ",
        " --completed_output_file {output_files$coloc}",
        " --worker_guid {gwas_info$metadata$guid}",
        " --worker_p_value_threshold {gwas_info$metadata$p_value_threshold}",
        "{compare_ids_arg}",
        " 2>&1"
      )
      output <- system(coloc_regions, wait = T, intern = T)
      check_pipeline_step_complete(output_files$coloc, block, output)
      gc()

      cluster_regions <- glue::glue(
        "Rscript cluster_studies_in_ld_block.R",
        " --ld_block {block} ",
        " --completed_output_file {output_files$clustering}",
        " --worker_guid {gwas_info$metadata$guid}",
        " 2>&1"
      )
      output <- system(cluster_regions, wait = T, intern = T)
      check_pipeline_step_complete(output_files$clustering, block, output)

      flog.info(paste(gwas_info$metadata$guid, "Time taken for block:", block, diff_time_taken(start_time)))
      return(block)
    },
    error = function(e) {
      flog.error(paste(gwas_info$metadata$guid, "Error processing block:", block, "-", e$message))
      return(NULL)
    }
  ))
}

check_pipeline_step_complete <- function(output_file, ld_block, output) {
  cmd_failed <- !is.null(attr(output, "status")) && attr(output, "status") != 0
  file_missing <- !file.exists(output_file)

  if (cmd_failed || file_missing) {
    fail_file <- glue::glue("{output_file}_failed.txt")
    writeLines(output, fail_file)
    error_msg <- glue::glue("{ld_block}: FAILED {output_file}")
    flog.error(error_msg)
    stop(error_msg)
  }
}

#' vroom can read .zip via archive connectivity but cannot write into archives.
#' @return Path to use with vroom_write (`.tsv` next to the archive when input is `.zip`).
gwas_summary_writable_path <- function(path) {
  if (!grepl("\\.zip$", path, ignore.case = TRUE)) {
    return(path)
  }
  writable_path <- file.path(
    dirname(path),
    paste0(tools::file_path_sans_ext(basename(path)), ".tsv")
  )
  return(writable_path)
}

get_gwas_data_from_oracle <- function(gwas_info) {
  if (is_test_run) {
    gwas_info$metadata$file_location <- gwas_info$file_location
    gwas_info$metadata$file_type <- extraction_file_types$csv
    gwas <- vroom::vroom(gwas_info$file_location, show_col_types = F)
    return(list(gwas_info = gwas_info, gwas = gwas))
  }

  local_file_path <- file.path(extracted_study_dir, basename(gwas_info$file_location))
  dir.create(dirname(local_file_path), recursive = TRUE, showWarnings = FALSE)

  download_cmd <- paste(
    "oci os object get",
    "--auth", "instance_principal",
    "--bucket-name", shQuote(oracle_bucket_name),
    "--name", shQuote(gwas_info$file_location),
    "--file", shQuote(local_file_path)
  )

  download_status <- system(download_cmd, wait = TRUE)

  if (download_status != 0 || !file.exists(local_file_path)) {
    error_msg <- paste(gwas_info$metadata$guid, "Failed to download file from Oracle bucket:", gwas_info$file_location)
    flog.error(error_msg)
    send_update_gwas_upload(gwas_info, FALSE, error_msg)
    stop(error_msg)
  }

  gwas_info$metadata$file_location <- local_file_path
  gwas_info$file_location <- local_file_path

  if (grepl(".vcf", local_file_path, ignore.case = TRUE)) {
    # TODO: Implement VCF support
    stop("Caught error: VCF support not yet implemented")
  } else {
    gwas_info$metadata$file_type <- extraction_file_types$csv
    gwas <- vroom::vroom(local_file_path, show_col_types = F)
  }

  return(list(gwas_info = gwas_info, gwas = gwas))
}

upload_results <- function(results, gwas_info) {
  bucket_prefix <- glue::glue("gwas_upload/{gwas_info$metadata$guid}/")

  cmd <- paste(
    "oci os object sync",
    "--auth", "instance_principal",
    "--bucket-name", shQuote(oracle_bucket_name),
    "--src-dir", shQuote(extracted_study_dir),
    "--prefix", shQuote(bucket_prefix),
    "--exclude", shQuote("study_metadata.json")
  )

  status <- system(cmd, wait = TRUE)

  if (status != 0) {
    error_msg <- paste(gwas_info$metadata$guid, "Failed to upload results to Oracle bucket")
    flog.error(error_msg)
    stop(error_msg)
  }

  flog.info(paste(gwas_info$metadata$guid, "Successfully uploaded results to Oracle bucket"))
  return()
}

send_update_gwas_upload <- function(gwas_info, success, failure_reason, results = NULL, message = NULL) {
  if (is_test_run) {
    return()
  }

  api_url <- glue::glue("https://gpmap.opengwas.io/api/v1/gwas/{gwas_info$metadata$guid}")
  flog.info(paste(gwas_info$metadata$guid, "Sending update to API:", api_url))

  if (success) {
    put_body <- list(
      success = success,
      coloc_pairs = results$coloc_pairwise_results,
      study_extractions = results$study_extractions,
      coloc_groups = results$coloc_clustered_results,
      associations = results$associations,
      rare_results = dplyr::select(results$rare_results, -dplyr::any_of("file"))
    )
    if (length(results$compare_updates) > 0) {
      put_body$compare_updates <- results$compare_updates
    }
    if (!is.null(message) && nzchar(message)) {
      put_body$message <- message
    }
  } else {
    put_body <- list(
      success = success,
      failure_reason = failure_reason
    )
  }

  response <- httr::PUT(
    url = api_url,
    body = jsonlite::toJSON(put_body, auto_unbox = TRUE, na = "null", digits = NA),
    httr::add_headers("Content-Type" = "application/json"),
    httr::timeout(1200)
  )
  if (httr::status_code(response) != 200) {
    error_msg <- paste(gwas_info$metadata$guid, "Error updating GWAS:", httr::content(response, "text"))
    flog.error(error_msg)
    stop(error_msg)
  }
}

delete_gwas <- function(guid) {
  flog.info(paste(guid, "Deleting GWAS"))
  all_delete_status <- c()
  delete_status <- system(paste0("rm -rf ", gwas_upload_dir, "gwas_upload/", guid), wait = TRUE)
  all_delete_status <- c(all_delete_status, delete_status)
  delete_status <- system(paste0("rm -rf ", gwas_upload_dir, "ld_blocks/gwas_upload/", guid), wait = TRUE)
  all_delete_status <- c(all_delete_status, delete_status)
  delete_status <- system(paste0("rm -rf ", gwas_upload_dir, "pipeline_metadata/gwas_upload/", guid), wait = TRUE)
  all_delete_status <- c(all_delete_status, delete_status)

  if (any(all_delete_status != 0)) {
    error_msg <- paste(guid, "Failed to delete GWAS")
    flog.error(error_msg)
  }
  return()
}

main()
