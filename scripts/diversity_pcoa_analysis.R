resolve_script_path <- function() {
  command_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(command_file) > 0) {
    return(normalizePath(sub("^--file=", "", command_file[1]), winslash = "/", mustWork = TRUE))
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
    if (nzchar(active_file)) return(normalizePath(active_file, winslash = "/", mustWork = TRUE))
  }
  stop("Could not locate this script. Run it from RStudio or with Rscript.")
}

script_path <- resolve_script_path()
project_root <- normalizePath(file.path(dirname(script_path), ".."), winslash = "/", mustWork = TRUE)
setwd(project_root)

required_packages <- c("vegan", "dplyr", "ggplot2", "patchwork", "showtext")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Missing required packages: ", paste(missing_packages, collapse = ", "),
       ". Run source('install_dependencies.R') from the repository root.")
}
invisible(lapply(required_packages, library, character.only = TRUE))
showtext::showtext_auto()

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

abundance_file <- resolve_input_file("ASV_TABLE", "asv_relative_abundance.tsv")
metadata_file <- resolve_input_file("SAMPLE_METADATA", "sample_metadata.tsv")metadata <- read.delim(metadata_file, check.names = FALSE, stringsAsFactors = FALSE)
if (!all(c("SampleID", "Group") %in% names(metadata))) {
  stop("Metadata must contain columns named 'SampleID' and 'Group'.")
}
metadata$SampleID <- as.character(metadata$SampleID)
metadata$Group <- as.character(metadata$Group)
abundance <- read.delim(abundance_file, row.names = 1, check.names = FALSE)
abundance <- as.matrix(abundance)
storage.mode(abundance) <- "numeric"
if (anyNA(abundance) || any(abundance < 0)) stop("Abundance table has missing or negative values.")
missing_samples <- setdiff(metadata$SampleID, colnames(abundance))
if (length(missing_samples) > 0) stop("Samples missing from abundance table: ", paste(missing_samples, collapse = ", "))

group_order <- c("NUA", "YP", "YC", "XP", "XC")
groups <- c(group_order[group_order %in% unique(metadata$Group)], setdiff(unique(metadata$Group), group_order))
metadata$Group <- factor(metadata$Group, levels = groups)
group_colors <- c(NUA = "#A6611A", YP = "#DFC27D", YC = "#80CDC1", XP = "#4393C3", XC = "#01665E")

output_dir <- file.path("results", "diversity_pcoa")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
base_theme <- ggplot2::theme_bw() + ggplot2::theme(
  plot.title = ggplot2::element_text(size = 10, face = "plain", color = "black", hjust = 0.5, family = "sans"),
  axis.title = ggplot2::element_text(size = 9, face = "plain", color = "black", family = "sans"),
  axis.text = ggplot2::element_text(size = 8, face = "plain", color = "black", family = "sans"),
  legend.title = ggplot2::element_text(size = 8, face = "plain", family = "sans"),
  legend.text = ggplot2::element_text(size = 7, family = "sans"),
  panel.grid = ggplot2::element_blank(),
  panel.border = ggplot2::element_blank(),
  axis.line = ggplot2::element_line(color = "black", linewidth = 0.4),
  plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
  panel.background = ggplot2::element_rect(fill = "transparent", color = NA),
  legend.background = ggplot2::element_rect(fill = "transparent", color = NA)
)

# Alpha-diversity indices use the same input orientation and scaling as the original workflow.
otu_for_alpha <- t(abundance)
if (max(otu_for_alpha) <= 1) otu_for_alpha <- round(otu_for_alpha * 10000) else otu_for_alpha <- round(otu_for_alpha)
alpha_diversity <- data.frame(
  SampleID = colnames(abundance),
  Chao1 = as.numeric(vegan::estimateR(otu_for_alpha)[2, ]),
  Shannon = as.numeric(vegan::diversity(t(abundance), index = "shannon")),
  Simpson = 1 - as.numeric(vegan::diversity(t(abundance), index = "simpson"))
)
alpha_diversity <- dplyr::left_join(alpha_diversity, metadata, by = "SampleID")
# Dunn's pairwise rank-sum comparisons with Benjamini-Hochberg correction.
dunn_bh <- function(data, metric, group_order) {
  values <- data[[metric]]
  group <- droplevels(data$Group)
  ranks <- rank(values, ties.method = "average")
  n_total <- length(values)
  tie_sizes <- as.numeric(table(values))
  rank_variance <- n_total * (n_total + 1) / 12 -
    sum(tie_sizes^3 - tie_sizes) / (12 * (n_total - 1))
  present_groups <- group_order[group_order %in% as.character(unique(group))]
  mean_ranks <- tapply(ranks, group, mean)
  pairs <- utils::combn(present_groups, 2, simplify = FALSE)
  result <- dplyr::bind_rows(lapply(pairs, function(pair) {
    g1 <- pair[1]
    g2 <- pair[2]
    n1 <- sum(group == g1)
    n2 <- sum(group == g2)
    rank_difference <- unname(mean_ranks[g1] - mean_ranks[g2])
    z_value <- rank_difference / sqrt(rank_variance * (1 / n1 + 1 / n2))
    data.frame(Metric = metric, Group1 = g1, Group2 = g2,
               MeanRankDifference = rank_difference, Z = z_value,
               P_value = 2 * stats::pnorm(-abs(z_value)))
  }))
  result$P_adjusted_BH <- stats::p.adjust(result$P_value, method = "BH")
  result$Significant <- result$P_adjusted_BH < 0.05
  result
}

# Assign compact letters so groups sharing a letter are not significantly different.
compact_letters <- function(pairwise, present_groups, mean_values) {
  ordered_groups <- present_groups[order(mean_values[present_groups], decreasing = TRUE)]
  ns <- matrix(TRUE, nrow = length(ordered_groups), ncol = length(ordered_groups),
               dimnames = list(ordered_groups, ordered_groups))
  for (i in seq_len(nrow(pairwise))) {
    g1 <- pairwise$Group1[i]
    g2 <- pairwise$Group2[i]
    ns[g1, g2] <- ns[g2, g1] <- !pairwise$Significant[i]
  }

  subsets <- unlist(lapply(2:length(ordered_groups), function(size) {
    utils::combn(ordered_groups, size, simplify = FALSE)
  }), recursive = FALSE)
  cliques <- Filter(function(s) all(ns[s, s][upper.tri(ns[s, s])]), subsets)
  if (length(cliques) > 0) {
    cliques <- cliques[order(vapply(cliques, length, integer(1)), decreasing = TRUE)]
  }
  uncovered <- character()
  for (i in seq_along(ordered_groups)) {
    if (i > 1) for (j in seq_len(i - 1)) {
      if (ns[ordered_groups[i], ordered_groups[j]]) {
        uncovered <- c(uncovered, paste(ordered_groups[j], ordered_groups[i], sep = "|"))
      }
    }
  }

  selected <- list()
  while (length(uncovered) > 0 && length(cliques) > 0) {
    edge_counts <- vapply(cliques, function(s) {
      edges <- unlist(lapply(seq_len(length(s) - 1), function(i) {
        paste(s[i], s[(i + 1):length(s)], sep = "|")
      }))
      sum(uncovered %in% edges)
    }, integer(1))
    best <- which.max(edge_counts)
    if (edge_counts[best] == 0) break
    chosen <- cliques[[best]]
    selected[[length(selected) + 1]] <- chosen
    covered <- unlist(lapply(seq_len(length(chosen) - 1), function(i) {
      paste(chosen[i], chosen[(i + 1):length(chosen)], sep = "|")
    }))
    uncovered <- setdiff(uncovered, covered)
    cliques <- cliques[-best]
  }
  while (length(uncovered) > 0) {
    edge <- strsplit(uncovered[1], "\\|")[[1]]
    selected[[length(selected) + 1]] <- edge
    uncovered <- setdiff(uncovered, paste(edge[1], edge[2], sep = "|"))
  }

  assigned <- setNames(rep("", length(ordered_groups)), ordered_groups)
  for (i in seq_along(selected)) {
    for (g in selected[[i]]) assigned[g] <- paste0(assigned[g], letters[i])
  }
  for (g in ordered_groups[assigned[ordered_groups] == ""]) {
    assigned[g] <- letters[length(selected) + 1]
    selected[[length(selected) + 1]] <- g
  }
  data.frame(Group = ordered_groups, Letter = assigned[ordered_groups], row.names = NULL)
}

alpha_metrics <- c("Shannon", "Chao1", "Simpson")
kw_results <- dplyr::bind_rows(lapply(alpha_metrics, function(metric) {
  test <- stats::kruskal.test(stats::reformulate("Group", response = metric), data = alpha_diversity)
  data.frame(Metric = metric, Statistic = unname(test$statistic),
             df = unname(test$parameter), P_value = test$p.value)
}))
dunn_results <- dplyr::bind_rows(lapply(alpha_metrics, function(metric) {
  dunn_bh(alpha_diversity, metric, groups)
}))

alpha_summary <- dplyr::bind_rows(lapply(alpha_metrics, function(metric) {
  summary <- alpha_diversity |>
    dplyr::group_by(Group) |>
    dplyr::summarise(Mean = mean(.data[[metric]], na.rm = TRUE),
                     SD = stats::sd(.data[[metric]], na.rm = TRUE), .groups = "drop")
  metric_pairs <- dunn_results[dunn_results$Metric == metric, , drop = FALSE]
  letters_df <- compact_letters(metric_pairs, groups[groups %in% as.character(summary$Group)],
                                setNames(summary$Mean, as.character(summary$Group)))
  dplyr::left_join(summary, letters_df, by = "Group") |>
    dplyr::mutate(Metric = metric, .before = 1)
}))

plot_alpha <- function(data, metric, plot_title) {
  letter_data <- alpha_summary[alpha_summary$Metric == metric, , drop = FALSE]
  value_range <- diff(range(data[[metric]], na.rm = TRUE))
  letter_data$LabelY <- vapply(as.character(letter_data$Group), function(g) {
    max(data[[metric]][data$Group == g], na.rm = TRUE) + 0.07 * value_range
  }, numeric(1))
  ggplot2::ggplot(data, ggplot2::aes_string(x = "Group", y = metric, fill = "Group")) +
    ggplot2::geom_boxplot(outlier.shape = NA, linewidth = 0.2, alpha = 0.8) +
    ggplot2::geom_jitter(width = 0.2, size = 0.8, alpha = 0.5) +
    ggplot2::geom_text(data = letter_data,
                       ggplot2::aes(x = Group, y = LabelY, label = Letter),
                       inherit.aes = FALSE, size = 3.5, family = "sans") +
    ggplot2::scale_fill_manual(values = group_colors) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.04, 0.16))) +
    ggplot2::labs(title = NULL, x = NULL, y = plot_title) + base_theme +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5), axis.title.y = ggplot2::element_text(angle = 90, vjust = 0.5))
}
plot_chao1 <- plot_alpha(alpha_diversity, "Chao1", "Chao1 Index")
plot_shannon <- plot_alpha(alpha_diversity, "Shannon", "Shannon Index")
plot_simpson <- plot_alpha(alpha_diversity, "Simpson", "Simpson Index")
ggplot2::ggsave(file.path(output_dir, "Chao1.pdf"), plot_chao1, width = 3.5, height = 3, units = "in", bg = "transparent")
ggplot2::ggsave(file.path(output_dir, "Shannon.pdf"), plot_shannon, width = 3.5, height = 3, units = "in", bg = "transparent")
ggplot2::ggsave(file.path(output_dir, "Simpson.pdf"), plot_simpson, width = 3.5, height = 3, units = "in", bg = "transparent")
alpha_summary <- (plot_chao1 | plot_shannon | plot_simpson) + patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "right")
ggplot2::ggsave(file.path(output_dir, "alpha_diversity_summary.pdf"), alpha_summary,
                width = 8.27, height = 3, units = "in", bg = "transparent")

# Bray-Curtis PCoA and PERMANOVA follow the original workflow settings.
bray_curtis <- vegan::vegdist(t(abundance), method = "bray")
pcoa_result <- stats::cmdscale(bray_curtis, k = 2, eig = TRUE)
pcoa_points <- as.data.frame(pcoa_result$points)
colnames(pcoa_points) <- c("PCoA1", "PCoA2")
pcoa_points$SampleID <- rownames(pcoa_points)
pcoa_points <- dplyr::left_join(pcoa_points, metadata, by = "SampleID")
eigen_percent <- round(pcoa_result$eig / sum(pcoa_result$eig) * 100, 2)
set.seed(123)
permanova <- vegan::adonis2(bray_curtis ~ Group, data = metadata)
r_squared <- round(permanova$R2[1], 3)
p_value <- permanova$`Pr(>F)`[1]
max_x <- max(abs(pcoa_points$PCoA1)) * 1.1
max_y <- max(abs(pcoa_points$PCoA2)) * 1.1
pcoa_plot <- ggplot2::ggplot(pcoa_points, ggplot2::aes(x = PCoA1, y = PCoA2, color = Group)) +
  ggplot2::geom_vline(xintercept = 0, color = "gray80", linetype = "solid", linewidth = 0.4) +
  ggplot2::geom_hline(yintercept = 0, color = "gray80", linetype = "solid", linewidth = 0.4) +
  ggplot2::geom_point(size = 5, alpha = 0.8, stroke = 0) +
  ggplot2::scale_color_manual(values = group_colors) +
  ggplot2::coord_fixed(xlim = c(-max_x, max_x), ylim = c(-max_y, max_y)) +
  ggplot2::labs(x = paste0("PCoA1 (", eigen_percent[1], "%)"),
                y = paste0("PCoA2 (", eigen_percent[2], "%)")) +
  ggplot2::annotate("text", x = max_x * 0.06, y = max_y * 0.92,
                    label = paste0("R² = ", r_squared, "\nP = ", p_value),
                    hjust = 0, vjust = 1, size = 4, family = "sans", fontface = "plain") +
  base_theme + ggplot2::theme(
    legend.position = "right", panel.border = ggplot2::element_blank(),
    axis.line = ggplot2::element_line(color = "black", linewidth = 0.2),
    legend.text = ggplot2::element_text(size = 9),
    legend.title = ggplot2::element_text(size = 10),
    axis.title = ggplot2::element_text(size = 12),
    axis.text = ggplot2::element_text(size = 11.5),
    legend.key.height = grid::unit(0.4, "cm"),
    legend.spacing.y = grid::unit(0.1, "cm")
  )
ggplot2::ggsave(file.path(output_dir, "PCoA_Bray_Curtis.pdf"), pcoa_plot,
                width = 4.5, height = 4, units = "in", bg = "transparent")
message("Alpha-diversity and PCoA analyses completed. PDF figures are saved in: ", output_dir)
