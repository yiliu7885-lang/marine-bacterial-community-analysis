resolve_script_path <- function() {
  command_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(command_file) > 0) {
    return(normalizePath(sub("^--file=", "", command_file[1]),
                         winslash = "/", mustWork = TRUE))
  }

  source_files <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) NA_character_ else as.character(frame$ofile)
  }, character(1))
  source_files <- source_files[!is.na(source_files)]
  if (length(source_files) > 0) {
    return(normalizePath(tail(source_files, 1), winslash = "/", mustWork = TRUE))
  }

  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    active_file <- rstudioapi::getActiveDocumentContext()$path
    if (nzchar(active_file)) {
      return(normalizePath(active_file, winslash = "/", mustWork = TRUE))
    }
  }

  stop("Could not locate this script. Run it from RStudio or with Rscript.")
}

script_path <- resolve_script_path()
project_root <- normalizePath(file.path(dirname(script_path), ".."),
                              winslash = "/", mustWork = TRUE)
setwd(project_root)

required_packages <- c(
  "igraph", "Hmisc", "reshape2", "dplyr",
  "ggplot2", "patchwork", "RColorBrewer"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop(
    "Missing required packages: ", paste(missing_packages, collapse = ", "),
    ". Run source('install_dependencies.R') from the repository root."
  )
}
invisible(lapply(required_packages, library, character.only = TRUE))

resolve_input_file <- function(environment_variable, default_filename) {
  input_path <- Sys.getenv(environment_variable, unset = "")
  if (!nzchar(input_path)) input_path <- file.path("data", default_filename)
  if (!file.exists(input_path)) {
    stop(
      "Input file not found: ", input_path,
      "\nSet ", environment_variable,
      " to the path of your local input file. See DATA_DICTIONARY.md."
    )
  }
  normalizePath(input_path, winslash = "/", mustWork = TRUE)
}

input_files <- list(
  abundance = resolve_input_file("ASV_TABLE", "asv_relative_abundance.tsv"),
  metadata = resolve_input_file("SAMPLE_METADATA", "sample_metadata.tsv"),
  taxonomy = resolve_input_file("TAXONOMY_TABLE", "taxonomy.tsv")
)

output_dir <- "results"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

metadata <- read.delim(input_files$metadata, check.names = FALSE,
                       stringsAsFactors = FALSE)
if (!all(c("SampleID", "Group") %in% names(metadata))) {
  stop("Metadata must contain columns named 'SampleID' and 'Group'.")
}
metadata$SampleID <- as.character(metadata$SampleID)
metadata$Group <- as.character(metadata$Group)

taxonomy <- read.delim(input_files$taxonomy, check.names = FALSE,
                       stringsAsFactors = FALSE)
if (!"id" %in% names(taxonomy)) names(taxonomy)[1] <- "id"
taxonomy$id <- as.character(taxonomy$id)

abundance <- read.delim(input_files$abundance, row.names = 1,
                        check.names = FALSE)
abundance <- as.matrix(abundance)
storage.mode(abundance) <- "numeric"
if (anyNA(abundance) || any(abundance < 0)) {
  stop("The abundance table contains missing or negative values.")
}

missing_samples <- setdiff(metadata$SampleID, colnames(abundance))
if (length(missing_samples) > 0) {
  stop("Metadata sample(s) missing from abundance table: ",
       paste(missing_samples, collapse = ", "))
}
if (anyDuplicated(metadata$SampleID)) stop("SampleID values must be unique.")

group_order <- c("NUA", "YP", "YC", "XP", "XC")
groups <- c(group_order[group_order %in% unique(metadata$Group)],
            setdiff(unique(metadata$Group), group_order))
metadata$Group <- factor(metadata$Group, levels = groups)

group_colors <- c(
  NUA = "#A6611A", YP = "#DFC27D", YC = "#80CDC1",
  XP = "#4393C3", XC = "#01665E"
)
if (any(!groups %in% names(group_colors))) {
  extra <- setdiff(groups, names(group_colors))
  extra_colors <- grDevices::hcl.colors(length(extra), palette = "Dark 3")
  group_colors <- c(group_colors, stats::setNames(extra_colors, extra))
}

prevalence_threshold <- 0.10
abundance_threshold <- 0.002
min_prevalence <- max(1, ceiling(ncol(abundance) * prevalence_threshold))
keep_asvs <- rowSums(abundance > abundance_threshold) >= min_prevalence
abundance_filtered <- abundance[keep_asvs, , drop = FALSE]
module_palette <- c(
  "#D18BFA", "#76C100", "#00C5FF", "#4A433E", "#FF8C00",
  "#FF5E8E", "#00BFA5", "#D7B1B1", "#C0C0C0"
)

safe_mean_distance <- function(graph) {
  tryCatch(igraph::mean_distance(graph, directed = FALSE),
           error = function(e) NA_real_)
}

natural_connectivity <- function(graph) {
  if (igraph::vcount(graph) == 0) return(0)
  adjacency <- as.matrix(igraph::as_adjacency_matrix(graph, sparse = FALSE))
  eigenvalues <- eigen(adjacency, only.values = TRUE)$values
  log(mean(exp(Re(eigenvalues))))
}

analyze_group <- function(group_name, sample_ids) {
  # Preserve the original abundance-table column order within each group.
  group_abundance <- abundance_filtered[
    , colnames(abundance_filtered) %in% sample_ids, drop = FALSE
  ]
  group_abundance <- group_abundance[rowSums(group_abundance) > 0, , drop = FALSE]
  if (ncol(group_abundance) < 3 || nrow(group_abundance) < 2) {
    warning("Skipping group with insufficient samples or ASVs: ", group_name)
    return(NULL)
  }

  correlation <- Hmisc::rcorr(t(group_abundance), type = "spearman")
  correlation_r <- correlation$r
  correlation_p <- correlation$P
  correlation_r[is.na(correlation_r) | is.na(correlation_p) |
                  correlation_p >= 0.05 | abs(correlation_r) <= 0.75] <- 0
  diag(correlation_r) <- 0

  edge_table <- reshape2::melt(correlation_r, varnames = c("Source", "Target"),
                               value.name = "Weight")
  edge_table$Source <- as.character(edge_table$Source)
  edge_table$Target <- as.character(edge_table$Target)
  edge_table <- edge_table[edge_table$Weight != 0 &
                             edge_table$Source < edge_table$Target, , drop = FALSE]
  if (nrow(edge_table) == 0) {
    warning("No edges passed the thresholds for group: ", group_name)
    return(NULL)
  }

  node_ids <- unique(c(edge_table$Source, edge_table$Target))
  node_table <- data.frame(id = node_ids, stringsAsFactors = FALSE) |>
    dplyr::left_join(taxonomy, by = "id")
  node_table[is.na(node_table)] <- "Unclassified"
  graph <- igraph::graph_from_data_frame(edge_table, directed = FALSE,
                                         vertices = node_table)
  graph <- igraph::delete_vertices(graph, igraph::V(graph)[igraph::degree(graph) == 0])

  community <- igraph::cluster_fast_greedy(graph)
  igraph::V(graph)$module <- igraph::membership(community)
  module_sizes <- sort(table(igraph::V(graph)$module), decreasing = TRUE)
  module_ids <- names(module_sizes)
  palette <- if (length(module_ids) <= length(module_palette)) {
    module_palette[seq_along(module_ids)]
  } else {
    c(module_palette, grDevices::colorRampPalette(
      RColorBrewer::brewer.pal(8, "Set2")
    )(length(module_ids) - length(module_palette)))
  }
  module_colors <- stats::setNames(palette, module_ids)
  igraph::V(graph)$color <- module_colors[as.character(igraph::V(graph)$module)]
  igraph::V(graph)$size <- 3
  igraph::V(graph)$frame.color <- "grey30"
  igraph::V(graph)$Degree <- igraph::degree(graph)

  golden_angle <- pi * (3 - sqrt(5))
  raw_coordinates <- matrix(0, nrow = igraph::vcount(graph), ncol = 2)
  for (i in seq_len(igraph::vcount(graph))) {
    radius <- sqrt(i)
    angle <- i * golden_angle
    raw_coordinates[i, 1] <- radius * cos(angle)
    raw_coordinates[i, 2] <- radius * sin(angle)
  }
  raw_angles <- atan2(raw_coordinates[, 2], raw_coordinates[, 1])
  position_order <- order(raw_angles)
  sorted_coordinates <- raw_coordinates[position_order, , drop = FALSE]
  node_order_by_module <- order(
    igraph::V(graph)$module, igraph::degree(graph),
    decreasing = c(FALSE, TRUE)
  )
  layout_coordinates <- matrix(0, nrow = igraph::vcount(graph), ncol = 2)
  layout_coordinates[node_order_by_module, ] <- sorted_coordinates
  edge_starts <- igraph::ends(graph, igraph::E(graph), names = FALSE)[, 1]
  igraph::E(graph)$color <- paste0(igraph::V(graph)$color[edge_starts], "66")
  igraph::E(graph)$width <- abs(igraph::E(graph)$Weight) * 1.0

  n_nodes <- igraph::vcount(graph)
  n_edges <- igraph::ecount(graph)
  topology <- data.frame(
    Group = group_name,
    Nodes = n_nodes,
    Edges = n_edges,
    Mean_Degree = mean(igraph::degree(graph)),
    Edge_Density = igraph::edge_density(graph),
    Mean_Path_Length = safe_mean_distance(graph),
    Diameter = tryCatch(igraph::diameter(graph, directed = FALSE),
                        error = function(e) NA_real_),
    Modularity = igraph::modularity(community)
  )

  degree_values <- igraph::degree(graph)
  node_table$Degree <- degree_values[match(node_table$id, names(degree_values))]
  hubs <- node_table[order(node_table$Degree, decreasing = TRUE), , drop = FALSE]
  hubs <- head(hubs, 50)
  hubs$Group <- group_name

  removed_grid <- seq(0, 0.5, by = 0.1)
  natural_results <- data.frame(
    Group = group_name, Proportion_Removed = removed_grid,
    Natural_Connectivity = NA_real_
  )
  for (i in seq_along(removed_grid)) {
    set.seed(123)
    n_remove <- round(removed_grid[i] * n_nodes)
    reduced_graph <- if (n_remove > 0) {
      igraph::delete_vertices(graph, sample(igraph::V(graph)$name, n_remove))
    } else graph
    natural_results$Natural_Connectivity[i] <- natural_connectivity(reduced_graph)
  }

  robustness_grid <- seq(0, 0.5, by = 0.05)
  robustness <- data.frame(
    Group = group_name, Proportion_Removed = robustness_grid,
    Targeted_Mean_Degree = NA_real_, Random_Mean_Degree = NA_real_,
    Targeted_Components = NA_integer_
  )
  for (i in seq_along(robustness_grid)) {
    n_remove <- ceiling(robustness_grid[i] * n_nodes)
    if (n_remove == 0) {
      targeted_graph <- graph
      random_graph <- graph
    } else {
      # Match the original workflow: reset the seed for each removal fraction.
      set.seed(123)
      random_nodes <- sample(igraph::V(graph)$name, n_remove)
      targeted_nodes <- igraph::V(graph)$name[
        order(igraph::degree(graph), decreasing = TRUE)
      ][seq_len(n_remove)]
      random_graph <- igraph::delete_vertices(graph, random_nodes)
      targeted_graph <- igraph::delete_vertices(graph, targeted_nodes)
    }
    robustness$Random_Mean_Degree[i] <- if (igraph::vcount(random_graph) > 0)
      mean(igraph::degree(random_graph)) else 0
    robustness$Targeted_Mean_Degree[i] <- if (igraph::vcount(targeted_graph) > 0)
      mean(igraph::degree(targeted_graph)) else 0
    robustness$Targeted_Components[i] <- igraph::components(targeted_graph)$no
  }

  relative_abundance <- t(group_abundance)
  sample_totals <- colSums(abundance[, sample_ids, drop = FALSE])
  relative_abundance <- sweep(relative_abundance, 1, sample_totals, "/")
  observed_cor <- stats::cor(relative_abundance, method = "spearman")
  permuted_cor <- matrix(0, nrow = ncol(relative_abundance),
                         ncol = ncol(relative_abundance))
  set.seed(123)
  for (i in seq_len(200)) {
    permuted_values <- apply(relative_abundance, 2, sample)
    permuted_cor <- permuted_cor + stats::cor(permuted_values, method = "spearman")
  }
  expected_cor <- permuted_cor / 200
  deviation <- observed_cor - expected_cor
  diag(deviation) <- 0
  positive_connectivity <- apply(deviation, 2, function(x) mean(x[x > 0], na.rm = TRUE))
  negative_connectivity <- apply(deviation, 2, function(x) mean(x[x < 0], na.rm = TRUE))
  positive_connectivity[!is.finite(positive_connectivity)] <- 0
  negative_connectivity[!is.finite(negative_connectivity)] <- 0
  cohesion <- data.frame(
    SampleID = rownames(relative_abundance),
    Positive_Cohesion = as.vector(relative_abundance %*% positive_connectivity),
    Negative_Cohesion = as.vector(relative_abundance %*% negative_connectivity),
    Group = group_name
  )
  cohesion$Negative_Positive_Ratio <- ifelse(
    cohesion$Positive_Cohesion == 0, 0,
    cohesion$Negative_Cohesion / cohesion$Positive_Cohesion
  )

  pdf(file.path(output_dir, paste0(group_name, "_network.pdf")),
      width = 3, height = 3.5, useDingbats = FALSE,
      family = "sans")
  graphics::par(mar = c(1, 1, 4, 1), bg = "transparent", lwd = 0.5)
  graphics::plot(graph, layout = layout_coordinates, vertex.label = NA,
                 edge.curved = 0.4, vertex.frame.width = 0.4)
  graphics::title(main = paste0("Network: ", group_name, "\nNodes=", n_nodes,
                                ", Links=", n_edges),
                   cex.main = 0.8, font.main = 1, family = "sans")
  grDevices::dev.off()

  list(Edges = edge_table, Nodes = node_table, Topology = topology,
       Hubs = hubs, Robustness = robustness,
       Natural_Connectivity = natural_results, Cohesion = cohesion,
       Graph = graph)
}

group_results <- list()
for (group_name in groups) {
  sample_ids <- metadata$SampleID[metadata$Group == group_name]
  result <- analyze_group(group_name, sample_ids)
  if (!is.null(result)) group_results[[group_name]] <- result
}
if (length(group_results) == 0) stop("No networks were generated.")

bind_result <- function(name) {
  dplyr::bind_rows(lapply(group_results, `[[`, name))
}
all_topology <- bind_result("Topology")
all_hubs <- bind_result("Hubs")
all_robustness <- bind_result("Robustness")
all_natural <- bind_result("Natural_Connectivity")
all_cohesion <- bind_result("Cohesion")

# Preserve the study's group order in all summary plots.
all_topology$Group <- factor(all_topology$Group, levels = groups)
all_hubs$Group <- factor(all_hubs$Group, levels = groups)
all_robustness$Group <- factor(all_robustness$Group, levels = groups)
all_natural$Group <- factor(all_natural$Group, levels = groups)
all_cohesion$Group <- factor(all_cohesion$Group, levels = groups)

minimum_nodes <- min(vapply(group_results, function(x) igraph::vcount(x$Graph), numeric(1)))
subsampling_iterations <- 20000
set.seed(123)
subsampling_summary <- dplyr::bind_rows(lapply(names(group_results), function(group_name) {
  graph <- group_results[[group_name]]$Graph
  node_names <- igraph::V(graph)$name
  edge_density_values <- numeric(subsampling_iterations)
  mean_degree_values <- numeric(subsampling_iterations)

  for (iteration in seq_len(subsampling_iterations)) {
    selected_nodes <- if (length(node_names) == minimum_nodes) node_names else
      sample(node_names, minimum_nodes, replace = FALSE)
    induced <- igraph::induced_subgraph(graph, vids = selected_nodes)
    edge_count <- igraph::ecount(induced)
    edge_density_values[iteration] <- edge_count / choose(minimum_nodes, 2)
    mean_degree_values[iteration] <- 2 * edge_count / minimum_nodes
  }

  data.frame(
    Group = group_name,
    Nodes = minimum_nodes,
    Mean_Edge_Density = mean(edge_density_values),
    Edge_Density_2.5th = stats::quantile(edge_density_values, 0.025),
    Edge_Density_97.5th = stats::quantile(edge_density_values, 0.975),
    Mean_Mean_Degree = mean(mean_degree_values),
    Mean_Degree_2.5th = stats::quantile(mean_degree_values, 0.025),
    Mean_Degree_97.5th = stats::quantile(mean_degree_values, 0.975)
  )
}))
subsampling_summary$Group <- factor(subsampling_summary$Group, levels = groups)
theme_base <- ggplot2::theme_bw() + ggplot2::theme(
  panel.grid = ggplot2::element_blank(),
  axis.text = ggplot2::element_text(color = "black"),
  plot.title = ggplot2::element_text(hjust = 0.5)
)
plot_robustness <- ggplot2::ggplot(all_robustness,
  ggplot2::aes(Proportion_Removed, Targeted_Mean_Degree, color = Group)) +
  ggplot2::geom_line() + ggplot2::geom_point(size = 1) +
  ggplot2::scale_color_manual(values = group_colors) + theme_base +
  ggplot2::labs(title = "Targeted node removal", x = "Proportion removed",
                y = "Mean degree")
plot_random <- ggplot2::ggplot(all_robustness,
  ggplot2::aes(Proportion_Removed, Random_Mean_Degree, color = Group)) +
  ggplot2::geom_line() + ggplot2::geom_point(size = 1) +
  ggplot2::scale_color_manual(values = group_colors) + theme_base +
  ggplot2::labs(title = "Random node removal", x = "Proportion removed",
                y = "Mean degree")
plot_natural <- ggplot2::ggplot(all_natural,
  ggplot2::aes(Proportion_Removed, Natural_Connectivity, color = Group)) +
  ggplot2::geom_line() + ggplot2::geom_point(size = 1) +
  ggplot2::scale_color_manual(values = group_colors) + theme_base +
  ggplot2::labs(title = "Natural connectivity decay", x = "Proportion removed",
                y = "Natural connectivity")
plot_pos_cohesion <- ggplot2::ggplot(all_cohesion,
  ggplot2::aes(Group, Positive_Cohesion, fill = Group)) +
  ggplot2::geom_boxplot(outlier.shape = NA) +
  ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 0.8) +
  ggplot2::scale_fill_manual(values = group_colors) + theme_base +
  ggplot2::labs(title = "Positive cohesion", x = NULL, y = "Positive cohesion")
plot_neg_cohesion <- ggplot2::ggplot(all_cohesion,
  ggplot2::aes(Group, abs(Negative_Cohesion), fill = Group)) +
  ggplot2::geom_boxplot(outlier.shape = NA) +
  ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 0.8) +
  ggplot2::scale_fill_manual(values = group_colors) + theme_base +
  ggplot2::labs(title = "Negative cohesion", x = NULL, y = "Absolute negative cohesion")
plot_cohesion_ratio <- ggplot2::ggplot(all_cohesion,
  ggplot2::aes(Group, abs(Negative_Positive_Ratio), fill = Group)) +
  ggplot2::geom_boxplot(outlier.shape = NA) +
  ggplot2::geom_jitter(width = 0.15, alpha = 0.4, size = 0.8) +
  ggplot2::scale_fill_manual(values = group_colors) + theme_base +
  ggplot2::labs(title = "Negative-to-positive cohesion ratio", x = NULL,
                y = "Absolute ratio")

summary_plot <- (plot_robustness | plot_random | plot_natural) /
  (plot_pos_cohesion | plot_neg_cohesion | plot_cohesion_ratio) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "right")
ggplot2::ggsave(file.path(output_dir, "network_summary.pdf"), summary_plot,
                width = 11, height = 7, units = "in", device = "pdf")

message("Network analysis completed. PDF figures are saved in: ", output_dir)
