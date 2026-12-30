source("constants.R")
library(dplyr)
dplyr.summarise.inform <- FALSE

set.seed(42) # cluster_infomap() is random

parser <- argparser::arg_parser("Cluster pairwise coloc results for an LD block")
parser <- argparser::add_argument(
  parser,
  "--ld_block",
  help = "LD block to cluster",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--completed_output_file",
  help = "Sentinel file to write once clustering is complete",
  type = "character"
)
parser <- argparser::add_argument(
  parser,
  "--block_list",
  help = "CSV of studies to exclude from clustering (columns: id_pattern, cis_trans)",
  type = "character",
  default = NA
)
parser <- argparser::add_argument(
  parser,
  "--worker_guid",
  help = "Worker GUID (if invoked by worker)",
  type = "character",
  default = NA
)

args <- argparser::parse_args(parser)

min_internal_degree_percentage <- 0.05
# rescue_low_power_studies(): the bar for new groups and strong clusters, and the least of any cluster that a satellite
# may colocalise with. Lowering the second lets weakly connected clusters gain studies that match their connectedness
rescue_min_connectedness <- 0.85
rescue_min_group_size <- 3
rescue_satellite_min_coverage <- 0.85

main <- function() {
  start_time <- Sys.time()

  if (!is.na(args$worker_guid)) {
    update_directories_for_worker(args$worker_guid)
  }

  paths <- ld_block_file_paths(args$ld_block, block_list = args$block_list)
  metadata_paths <- pipeline_metadata_file_paths()

  h4_threshold <- posterior_prob_h4_threshold
  message(glue::glue("{args$ld_block}: Clustering with H4 threshold {signif(h4_threshold, 3)}"))

  block <- vroom::vroom(metadata_paths$updated_ld_blocks, show_col_types = FALSE) |>
    dplyr::filter(data_dir == paths$ld_block_data)

  finemapped_studies <- if (file.exists(paths$finemapped_studies)) {
    vroom::vroom(paths$finemapped_studies, col_types = finemapped_column_types, show_col_types = FALSE) |>
      dplyr::arrange(unique_study_id)
  } else {
    data.frame()
  }

  coloc_results <- if (file.exists(paths$coloc_pairwise)) {
    vroom::vroom(paths$coloc_pairwise, delim = "\t", show_col_types = FALSE)
  } else {
    data.frame()
  }

  block_list <- NULL
  if (!is.null(args$block_list) && !is.na(args$block_list) && file.exists(args$block_list)) {
    block_list <- vroom::vroom(args$block_list, show_col_types = FALSE)
  }

  blocked_coloc_results <- NULL
  if (!is.null(block_list) && nrow(block_list) > 0) {
    # Blocked per credible set, as a study can have both cis and trans ones in an LD block
    finemapped_ids <- finemapped_studies$unique_study_id
    cis_trans_a <- finemapped_studies$cis_trans[match(coloc_results$unique_study_a, finemapped_ids)]
    cis_trans_b <- finemapped_studies$cis_trans[match(coloc_results$unique_study_b, finemapped_ids)]
    blocked_pair <- is_study_blocked(block_list, coloc_results$study_a, cis_trans_a) |
      is_study_blocked(block_list, coloc_results$study_b, cis_trans_b)
    blocked_coloc_results <- coloc_results |> dplyr::filter(blocked_pair)
    coloc_results <- coloc_results |> dplyr::filter(!blocked_pair)

    blocked <- is_study_blocked(block_list, finemapped_studies$study, finemapped_studies$cis_trans)
    finemapped_studies <- finemapped_studies |> dplyr::filter(!blocked)
  }

  nothing_to_cluster <- !file.exists(paths$finemapped_studies) ||
    nrow(block) == 0 ||
    nrow(finemapped_studies) == 0 ||
    nrow(coloc_results) == 0

  if (nothing_to_cluster) {
    message(glue::glue("{args$ld_block}: Nothing to cluster, writing empty clustered results."))
    vroom::vroom_write(empty_clustered_groups(), paths$clustered)
    vroom::vroom_write(data.frame(), args$completed_output_file)
    return()
  }

  finemapped_studies <- dplyr::arrange(finemapped_studies, unique_study_id) |>
    resolve_worker_file_paths()

  run_post_coloc_clustering(
    coloc_results = coloc_results,
    finemapped_studies = finemapped_studies,
    ld_block = args$ld_block,
    output_paths = paths,
    h4_threshold = h4_threshold,
    start_time = start_time,
    blocked_coloc_results = blocked_coloc_results
  )

  vroom::vroom_write(data.frame(), args$completed_output_file)
  return()
}

run_post_coloc_clustering <- function(
  coloc_results,
  finemapped_studies,
  ld_block,
  output_paths,
  h4_threshold = posterior_prob_h4_threshold,
  start_time = Sys.time(),
  blocked_coloc_results = NULL
) {
  can_cluster <- nrow(coloc_results) > 0 && "unique_study_a" %in% colnames(coloc_results)

  if (can_cluster) {
    coloc_results <- coloc_results |>
      dplyr::distinct(unique_study_a, unique_study_b, .keep_all = TRUE) |>
      dplyr::mutate(ld_block = ld_block)

    results <- prune_poor_finemapping_results(
      finemapped_studies,
      coloc_results,
      ld_block = ld_block,
      h4_threshold = h4_threshold
    )
    finemapped_studies <- results$finemapped_studies
    coloc_results <- results$coloc_results

    filtered_coloc_results <- coloc_results |>
      dplyr::filter(!ignore) |>
      dplyr::mutate(
        min_p_study_a = finemapped_studies$min_p[match(unique_study_a, finemapped_studies$unique_study_id)],
        min_p_study_b = finemapped_studies$min_p[match(unique_study_b, finemapped_studies$unique_study_id)]
      )

    clustered_results <- cluster_coloc_results(
      filtered_coloc_results,
      finemapped_studies,
      ld_block = ld_block,
      start_time = start_time,
      h4_threshold = h4_threshold
    )
    coloc_results <- mark_false_positives_and_negatives(
      coloc_results,
      clustered_results,
      h4_threshold = h4_threshold
    )

    message(
      glue::glue(
        "{ld_block}: Marked {sum(coloc_results$false_positive, na.rm = TRUE)} false positives and ",
        "{sum(coloc_results$false_negative, na.rm = TRUE)} false negatives"
      )
    )

    # the LBFs only pick each cluster's SNP, so only the clustered studies are read (a fraction of the block's studies),
    # without the satellites, which never move a cluster's SNP
    snp_groups <- dplyr::filter(clustered_results$groups, rescue_type != "satellite")
    clustered_studies <- finemapped_studies |>
      dplyr::filter(unique_study_id %in% snp_groups$unique_study_id)
    studies_to_colocalise <- load_studies_to_colocalise(clustered_studies)

    additional_data_per_cluster <- find_snp_and_connectedness_per_cluster(
      clustered_results$groups,
      studies_to_colocalise,
      filtered_coloc_results,
      h4_threshold = h4_threshold
    )

    if (nrow(clustered_results$groups) == 0) {
      clustered_results$groups <- data.frame(
        unique_study_id = character(),
        component = integer(),
        ld_block = character(),
        snp = character(),
        h4_connectedness = numeric(),
        h3_connectedness = numeric(),
        rescue_type = character()
      )
    } else {
      clustered_results$groups <- clustered_results$groups |>
        dplyr::mutate(ld_block = ld_block) |>
        dplyr::left_join(additional_data_per_cluster, by = "component") |>
        dplyr::relocate(rescue_type, .after = dplyr::last_col()) |>
        dplyr::arrange(component)
    }

    clustered_results$groups <- dplyr::bind_rows(clustered_results$groups)

    saveRDS(clustered_results, output_paths$igraph_clustered)
  } else {
    clustered_results <- list(
      groups = data.frame(
        unique_study_id = character(),
        component = integer(),
        ld_block = character(),
        snp = character(),
        h4_connectedness = numeric(),
        h3_connectedness = numeric(),
        rescue_type = character()
      )
    )
  }

  # The pairwise file is shared by every version, so the blocked pairs, which other versions need, are kept in it
  vroom::vroom_write(dplyr::bind_rows(coloc_results, blocked_coloc_results), output_paths$coloc_pairwise)
  vroom::vroom_write(clustered_results$groups, output_paths$clustered)

  return(coloc_results)
}

prune_poor_finemapping_results <- function(
  finemapped_studies,
  coloc_results,
  ld_block,
  h4_threshold = posterior_prob_h4_threshold
) {
  coloc_results$ignore <- FALSE
  coloc_results <- coloc_results |>
    dplyr::mutate(ignore = ignore | study_a == study_b & h4 >= h4_threshold)

  bad_unique_studies <- coloc_results |>
    dplyr::filter(ignore) |>
    dplyr::mutate(
      min_p_study_a = finemapped_studies[match(unique_study_a, finemapped_studies$unique_study_id), ]$min_p,
      min_p_study_b = finemapped_studies[match(unique_study_b, finemapped_studies$unique_study_id), ]$min_p,
      bad_unique_study = ifelse(min_p_study_a > min_p_study_b, unique_study_a, unique_study_b)
    ) |>
    dplyr::pull(bad_unique_study)

  if (length(bad_unique_studies) == 0) {
    return(list(finemapped_studies = finemapped_studies, coloc_results = coloc_results))
  }

  finemapped_studies <- finemapped_studies |>
    dplyr::mutate(ignore = ignore | unique_study_id %in% bad_unique_studies | min_p > lowest_p_value_threshold)

  message(glue::glue("{ld_block}: New number of studies to ignore: {length(bad_unique_studies)}"))
  return(list(finemapped_studies = finemapped_studies, coloc_results = coloc_results))
}

cluster_coloc_results <- function(
  coloc_results,
  finemapped_studies,
  ld_block,
  start_time,
  h4_threshold = posterior_prob_h4_threshold
) {
  unique_studies_to_ignore <- finemapped_studies$unique_study_id[finemapped_studies$ignore]
  coloc_results <- coloc_results |>
    dplyr::filter(
      !ignore &
        !unique_study_a %in% unique_studies_to_ignore &
        !unique_study_b %in% unique_studies_to_ignore
    )
  message(
    glue::glue("{ld_block}: Clustering {nrow(coloc_results)} coloc results starting {diff_time_taken(start_time)}")
  )

  h4_adj_mx <- make_adjacency_matrix(coloc_results, h4_threshold = h4_threshold)

  h4_graph <- igraph::graph_from_adjacency_matrix(h4_adj_mx, mode = "undirected", weighted = TRUE, diag = FALSE)

  graph_components <- igraph::components(h4_graph)
  vert_out_initial <- igraph::V(h4_graph)[graph_components$membership %in% which(graph_components$csize == 1)]
  h4_graph <- igraph::delete_vertices(h4_graph, vert_out_initial)

  message(glue::glue("{ld_block}: Pruning graph starting {diff_time_taken(start_time)}"))

  h4_graph_components <- igraph::components(h4_graph)
  pruned_studies <- c()
  pruned_edges <- data.frame(V1 = character(), V2 = character())

  modified_pruned_graph <- h4_graph
  if (h4_graph_components$no == 1) {
    message(glue::glue("Only one component found, only removing duplicate studies before assigning components"))
    pruned_studies <- find_duplicate_study_vertices(igraph::V(modified_pruned_graph)$name, finemapped_studies)
    if (length(pruned_studies) > 0) {
      message(glue::glue("Removing {length(pruned_studies)} duplicate studies from same study within the component"))
    }
  } else {
    message(glue::glue("{ld_block}: Clustering {h4_graph_components$no} components"))

    pruned_edge_ids <- c()

    if (igraph::vcount(modified_pruned_graph) > 0) {
      clustered_graph <- igraph::cluster_infomap(modified_pruned_graph, nb.trials = 20)
      clustered_memberships <- igraph::membership(clustered_graph)

      edge_list_names <- igraph::as_edgelist(modified_pruned_graph)
      if (nrow(edge_list_names) > 0) {
        for (i in seq_len(nrow(edge_list_names))) {
          v1_name <- edge_list_names[i, 1]
          v2_name <- edge_list_names[i, 2]
          comm_v1 <- clustered_memberships[v1_name]
          comm_v2 <- clustered_memberships[v2_name]

          if (comm_v1 != comm_v2) {
            pruned_edges <- rbind(
              pruned_edges,
              data.frame(V1 = edge_list_names[i, 1], V2 = edge_list_names[i, 2])
            )
            pruned_edge_ids <- c(pruned_edge_ids, i)
          }
        }
      }

      current_degrees <- igraph::degree(modified_pruned_graph)
      pruned_studies <- c(pruned_studies, names(current_degrees[current_degrees == 0]))

      for (comm_id in unique(clustered_memberships)) {
        current_community_vertices <- names(clustered_memberships[clustered_memberships == comm_id])

        if (length(current_community_vertices) == 0) {
          next
        }

        community_graph <- igraph::induced_subgraph(modified_pruned_graph, vids = current_community_vertices)
        internal_degrees <- igraph::degree(community_graph)
        max_degree_in_community <- max(internal_degrees)
        threshold_degree <- max_degree_in_community * min_internal_degree_percentage

        pruned_studies <- c(pruned_studies, names(internal_degrees[internal_degrees < threshold_degree]))
      }
      pruned_studies <- unique(pruned_studies)

      duplicate_removal_count <- 0
      for (comm_id in unique(clustered_memberships)) {
        current_community_vertices <- names(clustered_memberships[clustered_memberships == comm_id])

        if (length(current_community_vertices) <= 1) {
          next
        }

        vertices_to_remove <- find_duplicate_study_vertices(current_community_vertices, finemapped_studies)
        pruned_studies <- c(pruned_studies, vertices_to_remove)
        duplicate_removal_count <- duplicate_removal_count + length(vertices_to_remove)
      }
      pruned_studies <- unique(pruned_studies)

      if (duplicate_removal_count > 0) {
        message(glue::glue("Removing {duplicate_removal_count} duplicate studies from same study within communities"))
      }

      message(glue::glue("Removing {nrow(pruned_edges)} edges"))
      if (nrow(pruned_edges) > 0) {
        modified_pruned_graph <- igraph::delete_edges(
          modified_pruned_graph,
          edges = pruned_edge_ids
        )
      }
    }
  }

  if (length(pruned_studies) > 0) {
    graph_before_vertex_removal <- modified_pruned_graph
    for (study in pruned_studies) {
      if (!(study %in% igraph::V(graph_before_vertex_removal)$name)) next
      study_edges <- igraph::incident_edges(graph_before_vertex_removal, study)[[1]]
      if (length(study_edges) > 0) {
        edge_vertices <- igraph::ends(graph_before_vertex_removal, study_edges)
        pruned_edges <- rbind(
          pruned_edges,
          data.frame(V1 = edge_vertices[, 1], V2 = edge_vertices[, 2])
        )
      }
    }
  }

  message(glue::glue("Removing {length(pruned_studies)} vertices"))
  if (length(pruned_studies) > 0) {
    existing_vertices_to_remove <- intersect(pruned_studies, igraph::V(modified_pruned_graph)$name)
    if (length(existing_vertices_to_remove) > 0) {
      modified_pruned_graph <- igraph::delete_vertices(modified_pruned_graph, existing_vertices_to_remove)
    }
  }

  pruned_edges <- unique(pruned_edges)

  graph_components <- igraph::components(modified_pruned_graph)
  vert_out_initial <- igraph::V(modified_pruned_graph)[
    graph_components$membership %in% which(graph_components$csize == 1)
  ]
  modified_pruned_graph <- igraph::delete_vertices(modified_pruned_graph, vert_out_initial)
  modified_pruned_graph_components <- igraph::components(modified_pruned_graph)
  igraph::V(modified_pruned_graph)$component <- modified_pruned_graph_components$membership

  message(glue::glue("Outputting results in {diff_time_taken(start_time)}"))
  coloc_groups <- data.frame(
    unique_study_id = igraph::vertex_attr(modified_pruned_graph)$name,
    component = igraph::V(modified_pruned_graph)$component
  )

  rescued <- rescue_low_power_studies(
    coloc_results,
    h4_graph,
    coloc_groups,
    finemapped_studies,
    h4_threshold = h4_threshold
  )
  new_group_log <- dplyr::filter(rescued$rescue_log, rescue_type == "new_group")
  satellite_log <- dplyr::filter(rescued$rescue_log, rescue_type == "satellite")

  message(glue::glue("Summary of pruning:"))
  message(glue::glue("  Initial vertices (after H4 adj matrix): {igraph::vcount(h4_graph)}"))
  message(glue::glue("  Initial edges (after H4 adj matrix): {igraph::ecount(h4_graph)}"))
  message(glue::glue("  Final vertices after all pruning: {igraph::vcount(modified_pruned_graph)}"))
  message(glue::glue("  Final edges after all pruning: {igraph::ecount(modified_pruned_graph)}"))
  message(glue::glue("  Total vertices removed from clustering: {length(pruned_studies)}"))
  message(glue::glue("  Total edges removed from clustering: {nrow(pruned_edges)}"))
  message(glue::glue("  Low-power groups added: {nrow(new_group_log)} ({sum(new_group_log$n_added)} studies)"))
  message(glue::glue(
    "  Low-power satellites added to existing clusters: {sum(satellite_log$n_added)} ",
    "({sum(satellite_log$n_rejected)} rejected for lowering connectedness)"
  ))

  return(list(
    unpruned_graph = h4_graph,
    pruned_graph = modified_pruned_graph,
    groups = rescued$coloc_groups,
    pruned_edges = pruned_edges,
    raw_h4_components = rescued$raw_h4_components,
    rescue_log = rescued$rescue_log
  ))
}

#' Adds back low-power studies: those with an H4 link that the p-value cut in make_adjacency_matrix() removed
#'
#' The existing clusters and their members are unchanged. Two kinds of study are added, tagged in rescue_type:
#' * satellite: a study that colocalises with most of one existing cluster joins it, unless that would lower the
#'   cluster's connectedness below min(its connectedness now, rescue_min_connectedness)
#' * new_group: of the low-power studies left after that, a connected group where nearly all pairs colocalise becomes a
#'   new cluster, even if some of its studies also colocalise with others outside the group
#'
#' @param coloc_results Coloc results of the block, without ignored pairs and studies
#' @param h4_graph The H4 graph after the p-value cut, before any pruning. Its studies are never rescued
#' @param coloc_groups The existing clusters: unique_study_id and component
#' @return A list with coloc_groups (now with rescue_type), raw_h4_components (the components of the H4 graph without
#'   the p-value cut) and rescue_log (one row per new group, and per existing cluster that had candidate satellites)
rescue_low_power_studies <- function(
  coloc_results,
  h4_graph,
  coloc_groups,
  finemapped_studies,
  h4_threshold = posterior_prob_h4_threshold
) {
  # with no clusters, the igraph attributes that coloc_groups is made from are NULL
  coloc_groups <- data.frame(
    unique_study_id = as.character(coloc_groups$unique_study_id),
    component = as.integer(coloc_groups$component)
  ) |>
    dplyr::mutate(rescue_type = "none")

  tested_pairs <- data.frame(
    unique_study_a = coloc_results$unique_study_a,
    unique_study_b = coloc_results$unique_study_b,
    is_h4 = dplyr::coalesce(coloc_results$h4 >= h4_threshold, FALSE)
  )
  raw_h4_graph <- igraph::graph_from_data_frame(dplyr::filter(tested_pairs, is_h4), directed = FALSE)
  raw_h4_membership <- igraph::components(raw_h4_graph)$membership
  raw_h4_components <- data.frame(
    unique_study_id = as.character(names(raw_h4_membership)),
    component = as.integer(raw_h4_membership)
  )
  study_info <- finemapped_studies[match(raw_h4_components$unique_study_id, finemapped_studies$unique_study_id), ]
  h4_studies <- raw_h4_components |>
    dplyr::mutate(
      study = study_info$study,
      min_p = study_info$min_p,
      low_power = !unique_study_id %in% igraph::V(h4_graph)$name
    )

  # Satellites. A study's cluster is the one it is in, or the only one it colocalises with enough of to join
  tested_pairs <- tested_pairs |>
    dplyr::mutate(
      cluster_a = coloc_groups$component[match(unique_study_a, coloc_groups$unique_study_id)],
      cluster_b = coloc_groups$component[match(unique_study_b, coloc_groups$unique_study_id)]
    )
  clusters <- tested_pairs |>
    dplyr::filter(cluster_a == cluster_b) |>
    dplyr::group_by(component = cluster_a) |>
    dplyr::summarise(n_h4 = sum(is_h4), n_tested = dplyr::n()) |>
    dplyr::inner_join(dplyr::count(coloc_groups, component, name = "size"), by = "component") |>
    dplyr::mutate(connectedness = n_h4 / n_tested)

  h4_pairs <- dplyr::filter(tested_pairs, is_h4)
  candidates <- data.frame(
    unique_study_id = c(h4_pairs$unique_study_a, h4_pairs$unique_study_b),
    component = c(h4_pairs$cluster_b, h4_pairs$cluster_a)
  ) |>
    dplyr::filter(!is.na(component) & unique_study_id %in% h4_studies$unique_study_id[h4_studies$low_power]) |>
    dplyr::count(unique_study_id, component, name = "n_cluster_h4") |>
    dplyr::inner_join(clusters, by = "component") |>
    dplyr::mutate(coverage = n_cluster_h4 / size) |>
    dplyr::filter(
      coverage >= pmax(rescue_satellite_min_coverage, pmin(rescue_min_connectedness, connectedness))
    ) |>
    dplyr::add_count(unique_study_id, name = "n_clusters") |>
    dplyr::filter(n_clusters == 1) |>
    dplyr::inner_join(dplyr::select(h4_studies, unique_study_id, study, min_p), by = "unique_study_id") |>
    dplyr::arrange(component, dplyr::desc(coverage), min_p)

  pairs_per_cluster <- tested_pairs |>
    dplyr::mutate(
      cluster_a = dplyr::coalesce(cluster_a, candidates$component[match(unique_study_a, candidates$unique_study_id)]),
      cluster_b = dplyr::coalesce(cluster_b, candidates$component[match(unique_study_b, candidates$unique_study_id)])
    ) |>
    dplyr::filter(cluster_a == cluster_b & cluster_a %in% candidates$component)
  pairs_per_cluster <- split(pairs_per_cluster, pairs_per_cluster$cluster_a)

  # Satellites often don't colocalise with each other, so they join one at a time, the best connected first.
  # Unnamed, as bind_rows() reads a named list as one data frame
  satellites <- lapply(unname(split(candidates, candidates$component)), function(cluster_candidates) {
    cluster <- cluster_candidates[1, ]
    members <- coloc_groups$unique_study_id[coloc_groups$component == cluster$component]
    member_studies <- finemapped_studies$study[match(members, finemapped_studies$unique_study_id)]

    pairs <- pairs_per_cluster[[as.character(cluster$component)]]
    ids <- c(members, cluster_candidates$unique_study_id)
    h4_matrix <- matrix(NA, length(ids), length(ids), dimnames = list(ids, ids))
    h4_matrix[cbind(pairs$unique_study_a, pairs$unique_study_b)] <- pairs$is_h4
    h4_matrix[cbind(pairs$unique_study_b, pairs$unique_study_a)] <- pairs$is_h4

    n_h4 <- cluster$n_h4
    n_tested <- cluster$n_tested
    added <- character()
    n_rejected <- 0

    for (i in seq_len(nrow(cluster_candidates))) {
      if (cluster_candidates$study[i] %in% member_studies) next

      candidate_pairs <- h4_matrix[cluster_candidates$unique_study_id[i], c(members, added)]
      new_n_h4 <- n_h4 + sum(candidate_pairs, na.rm = TRUE)
      new_n_tested <- n_tested + sum(!is.na(candidate_pairs))
      if (new_n_h4 / new_n_tested < min(cluster$connectedness, rescue_min_connectedness)) {
        n_rejected <- n_rejected + 1
        next
      }

      n_h4 <- new_n_h4
      n_tested <- new_n_tested
      added <- c(added, cluster_candidates$unique_study_id[i])
      member_studies <- c(member_studies, cluster_candidates$study[i])
    }

    return(list(
      studies = dplyr::tibble(unique_study_id = added, component = cluster$component, rescue_type = "satellite"),
      log = data.frame(
        component = cluster$component,
        rescue_type = "satellite",
        baseline_size = cluster$size,
        final_size = cluster$size + length(added),
        baseline_connectedness = cluster$connectedness,
        final_connectedness = n_h4 / n_tested,
        n_added = length(added),
        n_rejected = n_rejected
      )
    ))
  })

  # New groups, from the low-power studies that joined no cluster. A group's links to anything else don't matter.
  # Untested pairs count against a group, so its connectedness is over all possible pairs
  satellite_studies <- unlist(lapply(satellites, function(satellite) satellite$studies$unique_study_id))
  leftover_studies <- setdiff(h4_studies$unique_study_id[h4_studies$low_power], satellite_studies)
  leftover_pairs <- tested_pairs |>
    dplyr::filter(unique_study_a %in% leftover_studies & unique_study_b %in% leftover_studies)
  leftover_graph <- leftover_pairs |>
    dplyr::filter(is_h4) |>
    dplyr::select(unique_study_a, unique_study_b) |>
    igraph::graph_from_data_frame(directed = FALSE)
  leftover_membership <- igraph::components(leftover_graph)$membership
  leftover_studies <- data.frame(
    unique_study_id = as.character(names(leftover_membership)),
    component = as.integer(leftover_membership)
  ) |>
    dplyr::inner_join(dplyr::select(h4_studies, unique_study_id, study), by = "unique_study_id")

  new_groups <- leftover_studies |>
    dplyr::group_by(component) |>
    dplyr::summarise(size = dplyr::n(), no_repeated_study = !anyDuplicated(study)) |>
    dplyr::filter(no_repeated_study & size >= rescue_min_group_size)

  new_groups <- leftover_pairs |>
    dplyr::mutate(
      component = leftover_studies$component[match(unique_study_a, leftover_studies$unique_study_id)],
      component_b = leftover_studies$component[match(unique_study_b, leftover_studies$unique_study_id)]
    ) |>
    dplyr::filter(component == component_b & component %in% new_groups$component) |>
    dplyr::group_by(component) |>
    dplyr::summarise(n_h4 = sum(is_h4), n_tested = dplyr::n()) |>
    dplyr::inner_join(new_groups, by = "component") |>
    dplyr::filter(n_h4 / choose(size, 2) >= rescue_min_connectedness) |>
    dplyr::mutate(new_component = max(0L, coloc_groups$component) + dplyr::row_number())

  new_group_studies <- leftover_studies |>
    dplyr::inner_join(dplyr::select(new_groups, component, new_component), by = "component") |>
    dplyr::transmute(unique_study_id, component = new_component, rescue_type = "new_group")

  new_group_log <- new_groups |>
    dplyr::transmute(
      component = new_component,
      rescue_type = "new_group",
      baseline_size = 0L,
      final_size = size,
      baseline_connectedness = NA_real_,
      final_connectedness = n_h4 / n_tested,
      n_added = size,
      n_rejected = 0
    )

  return(list(
    coloc_groups = dplyr::bind_rows(coloc_groups, new_group_studies, lapply(satellites, `[[`, "studies")),
    raw_h4_components = raw_h4_components,
    rescue_log = dplyr::bind_rows(new_group_log, lapply(satellites, `[[`, "log"))
  ))
}

#' For each study with more than one credible set among the vertices, finds all but its most significant one
find_duplicate_study_vertices <- function(vertices, finemapped_studies) {
  study_info <- dplyr::filter(finemapped_studies, unique_study_id %in% vertices)
  study_counts <- table(study_info$study)
  duplicate_studies <- names(study_counts[study_counts > 1])

  vertices_to_remove <- c()
  for (duplicate_study in duplicate_studies) {
    duplicate_study_info <- dplyr::filter(study_info, study == duplicate_study)

    # tie-break on bp in case multiple signals share the minimum min_p (e.g. both underflowed to 0)
    best_vertex <- duplicate_study_info$unique_study_id[
      order(duplicate_study_info$min_p, duplicate_study_info$bp)[1]
    ]
    vertices_to_remove <- c(vertices_to_remove, setdiff(duplicate_study_info$unique_study_id, best_vertex))
  }
  return(vertices_to_remove)
}

mark_false_positives_and_negatives <- function(
    coloc_results,
    clustered_results,
    h4_threshold = posterior_prob_h4_threshold) {
  coloc_results$false_positive <- F
  coloc_results$false_negative <- F

  pruned_edges <- clustered_results$pruned_edges
  cluster_groups <- clustered_results$groups

  if (nrow(pruned_edges) > 0) {
    pruned_pairs <- data.frame(
      study_a = c(pruned_edges$V1, pruned_edges$V2),
      study_b = c(pruned_edges$V2, pruned_edges$V1)
    )

    matches <- merge(coloc_results, pruned_pairs,
      by.x = c("unique_study_a", "unique_study_b"),
      by.y = c("study_a", "study_b"),
      all.x = FALSE
    )

    if (nrow(matches) > 0) {
      coloc_results$pair_id <- paste(coloc_results$unique_study_a, coloc_results$unique_study_b, sep = "_")
      matches$pair_id <- paste(matches$unique_study_a, matches$unique_study_b, sep = "_")

      coloc_results$false_positive[
        coloc_results$pair_id %in% matches$pair_id &
          coloc_results$h4 > h4_threshold
      ] <- TRUE
      coloc_results$pair_id <- NULL
    }
  }

  if (nrow(cluster_groups) > 0) {
    study_to_component <- setNames(cluster_groups$component, cluster_groups$unique_study_id)

    coloc_results$component_a <- study_to_component[coloc_results$unique_study_a]
    coloc_results$component_b <- study_to_component[coloc_results$unique_study_b]

    same_component_mask <- !is.na(coloc_results$component_a) &
      !is.na(coloc_results$component_b) &
      coloc_results$component_a == coloc_results$component_b &
      coloc_results$h4 < h4_threshold

    coloc_results$false_negative[same_component_mask] <- TRUE

    coloc_results$component_a <- NULL
    coloc_results$component_b <- NULL
  }

  return(coloc_results)
}

make_adjacency_matrix <- function(coloc_results, h4_threshold = posterior_prob_h4_threshold) {
  pvals <- pmax(coloc_results$min_p_study_a, coloc_results$min_p_study_b)
  weights <- weights_from_pvals(pvals) * ifelse(coloc_results$h4 >= h4_threshold, 1, 0)
  coloc_results <- coloc_results |> dplyr::mutate(weight = weights)

  h4_adj_mx <- rbind(
    coloc_results |>
      dplyr::select(a = unique_study_a, b = unique_study_b, weight = weight) |>
      dplyr::group_by(a, b) |>
      dplyr::summarise(weight = max(weight), .groups = "keep"),
    coloc_results |>
      dplyr::select(a = unique_study_b, b = unique_study_a, weight = weight) |>
      dplyr::group_by(a, b) |>
      dplyr::summarise(weight = max(weight), .groups = "keep")
  ) |>
    dplyr::distinct() |>
    tidyr::pivot_wider(names_from = a, values_from = weight) |>
    tibble::column_to_rownames("b") |>
    as.matrix()

  h4_adj_mx <- h4_adj_mx[, rownames(h4_adj_mx)]
  diag(h4_adj_mx) <- 0
  h4_adj_mx[is.na(h4_adj_mx)] <- 0
  h4_adj_mx[h4_adj_mx < h4_threshold] <- 0

  return(h4_adj_mx)
}

weights_from_pvals <- function(pvals, threshold1 = 1e-4, threshold2 = 5e-8, attenuation = 4, lowest_weight = 0.5) {
  w <- -log10(pvals) %>%
    pmax(., -log10(threshold1)) %>%
    pmin(., -log10(threshold2)) %>%
    {
      . - (-log10(threshold1))
    } %>%
    {
      . / (-log10(threshold2) - (-log10(threshold1)))
    }
  w <- w^attenuation * (1 - lowest_weight) + (lowest_weight)
  return(w)
}

find_snp_and_connectedness_per_cluster <- function(
    coloc_groups,
    studies_to_colocalise,
    coloc_results,
    h4_threshold = posterior_prob_h4_threshold) {
  components <- unique(coloc_groups$component)
  snp_and_connectedness_per_cluster <- lapply(components, function(component) {
    group_studies <- coloc_groups$unique_study_id[coloc_groups$component == component]
    snp_studies <- coloc_groups$unique_study_id[
      coloc_groups$component == component & coloc_groups$rescue_type != "satellite"
    ]

    all_lbf_vectors <- lapply(snp_studies, function(study_id) {
      return(studies_to_colocalise[[study_id]])
    })
    all_lbf_vectors <- all_lbf_vectors[!sapply(all_lbf_vectors, is.null)]

    if (length(all_lbf_vectors) == 0) {
      message(glue::glue("No LBF vectors found for component {component}"))
      message(glue::glue('Studies in component: {paste(group_studies, collapse = ", ")}'))
      message(names(studies_to_colocalise))
      return(data.frame(component = component, snp = NA_character_, h4_connectedness = 0, h3_connectedness = 0))
    }

    # Sum of each SNP's LBF over the cluster's studies (the first value when a study lists a SNP twice), summed in
    # study order, by SNP in order of first appearance
    all_lbf_vectors <- lapply(all_lbf_vectors, function(vec) {
      return(vec[!duplicated(names(vec))])
    })
    all_snps <- unique(unlist(lapply(all_lbf_vectors, names)))
    cumulative_lbf <- tapply(
      unlist(all_lbf_vectors, use.names = FALSE),
      factor(unlist(lapply(all_lbf_vectors, names)), levels = all_snps),
      sum,
      na.rm = TRUE
    )

    snp <- names(cumulative_lbf)[which.max(cumulative_lbf)]

    coloc_results_per_cluster <- coloc_results[
      coloc_results$unique_study_a %in% group_studies &
        coloc_results$unique_study_b %in% group_studies,
    ]

    total_pairs <- nrow(coloc_results_per_cluster)

    total_pairs_with_h4 <- sum(coloc_results_per_cluster$PP.H4.abf >= h4_threshold, na.rm = TRUE)
    total_pairs_with_h3 <- sum(coloc_results_per_cluster$PP.H3.abf >= h4_threshold, na.rm = TRUE)
    h4_connectedness <- total_pairs_with_h4 / total_pairs
    h3_connectedness <- total_pairs_with_h3 / total_pairs

    return(data.frame(
      component = component,
      snp = snp,
      h4_connectedness = h4_connectedness,
      h3_connectedness = h3_connectedness
    ))
  }) |> dplyr::bind_rows()

  return(snp_and_connectedness_per_cluster)
}

empty_clustered_groups <- function() {
  return(data.frame(
    unique_study_id = character(),
    component = integer(),
    ld_block = character(),
    snp = character(),
    h4_connectedness = numeric(),
    h3_connectedness = numeric(),
    rescue_type = character()
  ))
}

load_studies_to_colocalise <- function(finemapped_subset) {
  studies_to_colocalise <- lapply(seq_len(nrow(finemapped_subset)), function(i) {
    file <- finemapped_subset$file[i]

    if (!file.exists(file)) {
      message(glue::glue("{file} does not exist, skipping."))
      return(NULL)
    }

    gwas <- data.table::fread(
      file,
      sep = "\t",
      select = c("SNP", "LBF"),
      colClasses = c(SNP = "character", LBF = "numeric"),
      verbose = FALSE,
      showProgress = FALSE,
      nThread = 1
    )

    lbf_vector <- gwas$LBF
    names(lbf_vector) <- gwas$SNP
    rm(gwas)

    return(lbf_vector)
  })
  names(studies_to_colocalise) <- finemapped_subset$unique_study_id
  studies_to_colocalise <- studies_to_colocalise[!sapply(studies_to_colocalise, is.null)]
  return(studies_to_colocalise)
}

invisible(main())
