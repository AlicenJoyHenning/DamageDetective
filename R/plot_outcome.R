#' plot_simulation_outcome
#'
#' Function to generate quality control plots for the altered counts.
#'
#' This function generates a combined plot of the altered (post-simulation)
#' data only, made up of three panels:
#'
#' 1. mitochondrial proportion against the number of features, with cells
#'    coloured by their damage level;
#' 2. mitochondrial proportion against ribosomal proportion, with cells
#'    coloured by their damage level;
#' 3. gene dropout (percentage of cells in which a gene is not detected)
#'    against mean gene expression, showing the data points only, colored by
#'    gene group (mitochondrial, ribosomal, nuclear or other).
#'
#' @param qc_summary A data frame containing the quality control summary for
#'  cells.
#' @param target_damage Numeric vector specifying the target damage levels
#'  for colour scaling.
#' @param palette A character vector specifying the colour gradient used for
#'  colouring the damage levels.
#' @param base_size Numeric base font size for the plots.
#' @param count_matrix The altered count matrix (genes in rows, cells in
#'  columns; a base matrix or sparse Matrix) used to compute gene dropout. If
#'  NULL, the dropout panel is omitted.
#' @param organism String ("Hsap" or "Mmus") or a named list, as accepted by
#'  `simulate_counts()`, defining the mitochondrial, ribosomal and nuclear
#'  genes used to color the dropout panel.
#' @return A `ggplot2`/`patchwork` object containing the altered-count plots.
#' @import ggplot2
#' @importFrom dplyr select rename mutate filter bind_rows
#' @importFrom tidyr pivot_longer
#' @importFrom scales rescale
#' @importFrom patchwork wrap_plots
#' @keywords internal
plot_simulation_outcome <- function(
    qc_summary,
    target_damage =  c(0.1, 0.8),
    palette = c("grey", "#7023FD", "#E60006"),
    base_size = 14,
    count_matrix = NULL,
    organism = "Hsap"
) {
  # Mito. prop vs features and mito. prop vs ribo. prop (altered counts)
  altered_counts_plot <- plot_altered_counts(
    qc_summary = qc_summary,
    palette = palette,
    target_damage = target_damage,
    base_size = base_size
  )

  if (is.null(count_matrix)) {
    message("No 'count_matrix' supplied: gene dropout plot omitted.")
    return(altered_counts_plot)
  }

  # Gene dropout vs mean expression (altered counts)
  dropout_plot <- plot_gene_dropout(
    count_matrix = count_matrix,
    base_size = base_size,
    organism = organism
  )

  # Combine & return
  final_plot <- patchwork::wrap_plots(
    altered_counts_plot, dropout_plot,
    nrow = 1, widths = c(2, 1)
  )

  return(final_plot)

}

#' plot_detection_outcome
#'
#' Function to generate a plot showing the distribution of quality control
#' metrics across altered data.
#'
#' This function visualizes the distribution of features and proportions of
#'  mitochondrial and ribosomal genes for altered cells, coloring the points by
#'  their damage levels. It helps in assessing how well the damage detection
#'  process has classified cells based on their quality control metrics.
#'
#' @param qc_summary A data frame containing the quality control summary for
#' cells.
#' @param target_damage Numeric vector specifying the target damage levels for
#' color scaling.
#' @param palette A character vector specifying the color gradient used for
#' coloring the damage levels.
#'
#' @return A `ggplot2` object representing the scatter plot of quality
#' control metrics.
#' @importFrom ggplot2 ggplot aes geom_point facet_wrap
#' @importFrom ggplot2 scale_y_continuous labs theme_minimal
#' @importFrom dplyr select rename mutate filter bind_rows
#' @importFrom scales rescale
#' @keywords internal
plot_detection_outcome <- function(
  qc_summary,
  target_damage =  c(0.1, 0.8),
  palette = c("grey", "#7023FD", "#E60006"),
  base_size = 14
) {
  # Isolate columns of interest
  qc_summary_long <- qc_summary %>%
    dplyr::select(features,
                  mt.prop,
                  rb.prop,
                  DamageDetective) %>%
    dplyr::rename(
      Features = features,
      `Mito. prop` = mt.prop,
      `Ribo. prop` = rb.prop
    ) %>%
    tidyr::pivot_longer(
      cols = c(Features, `Ribo. prop`),
      names_to = "X_Variable",
      values_to = "X_Value"
    )

  # Create scatter plot showing QC metric distribution
  final_plot <- ggplot2::ggplot(qc_summary_long,
                                aes(x = .data$X_Value,
                                    y = .data$`Mito. prop`,
                                    color = .data$DamageDetective)) +
    ggplot2::geom_point(alpha = 0.7, size = 0.7) +
    facet_wrap(~ .data$X_Variable,
               scales = "free_x",
               strip.position = "bottom") +
    ggplot2::scale_color_gradientn(
      colours = palette,
      values = scales::rescale(target_damage),
      guide = guide_colorbar(
        title.position = "top",
        barwidth = 10
      )
    ) +
    ggplot2::labs(x = NULL, y = "Mito. prop", color = "Damage score") +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.background = element_rect(fill = "#F5F5F5", color = NA),
      panel.grid.minor = element_blank(),
      axis.ticks = element_blank(),
      axis.title.y = element_text(face = "bold", size = base_size, vjust = 2),
      axis.title.x = element_text(face = "bold", size = base_size),
      strip.text = element_text(face = "bold", size = base_size * 0.9),
      strip.placement = "outside",
      legend.position = "bottom",
      legend.title = element_text(
        face = "bold", hjust = 0.5, vjust = 2, size = base_size),
      legend.margin = margin(t = 0, b = 0),
      legend.key.height = unit(0.5, "cm")
    )

  return(final_plot)
}

#' plot_altered_counts
#'
#' Function to generate a scatter plot of quality control metrics for altered
#' data.
#'
#' This function visualizes the distribution of features and proportions of
#' mitochondrial and ribosomal genes for cells with altered counts. It also
#' adds a reference point to help assess the quality of altered data against
#' the expected distributions.
#'
#' @param qc_summary A data frame containing the quality control summary for
#' cells.
#' @param palette A character vector specifying the color gradient used for
#' coloring the damage levels.
#' @param target_damage Numeric vector specifying the target damage levels for
#' color scaling.
#'
#' @return A list containing the plot object
#' @importFrom ggplot2 ggplot aes geom_point facet_wrap
#' @importFrom ggplot2 scale_y_continuous labs theme_minimal
#' @importFrom dplyr select rename mutate filter bind_rows
#' @importFrom tidyr pivot_longer
#' @importFrom scales rescale
#' @keywords internal
plot_altered_counts <- function(
  qc_summary,
  palette = c("grey", "#7023FD", "#E60006"),
  target_damage = c(0.5, 1),
  base_size = 14
){
  # Isolate altered counts for visualizing QC metrics
  qc_summary_long_filtered <- qc_summary %>%
    tidyr::pivot_longer(
      cols = c(Original_Features, New_Features,
               Original_MitoProp, New_MitoProp,
               Original_RiboProp, New_RiboProp),
      names_to = c("State", ".value"),
      names_pattern = "(Original|New)_(.*)"
    ) %>%
    dplyr::mutate(
      State = factor(ifelse(
        .data$State == "Original", "Original", "Altered"),
        levels = c("Original", "Altered")
      )
    ) %>%
    dplyr::rename(
      `Ribo. prop` = RiboProp
    ) %>%
    dplyr::filter(.data$State == "Altered") %>%
    tidyr::pivot_longer(
      cols = c(Features, `Ribo. prop`),
      names_to = "X_Variable",
      values_to = "X_Value"
    )

  # Create scatter plot showing QC metric distribution
  plot <- ggplot2::ggplot(qc_summary_long_filtered,
                          aes(x = .data$X_Value,
                              y = .data$MitoProp,
                              color = .data$Damaged_Level)) +
    ggplot2::geom_point(alpha = 0.7, size = 0.7) +
    facet_wrap(~ .data$X_Variable,
               scales = "free_x",
               strip.position = "bottom") +
    ggplot2::scale_color_gradientn(
      colours = palette,
      values = scales::rescale(target_damage),
      guide = guide_colorbar(
        title.position = "top",
        barwidth = 10
      )
    ) +
    # ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = NULL, y = "Mito. prop", color = "Damage score") +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.background = element_rect(fill = "#F5F5F5", color = NA),
      panel.grid.minor = element_blank(),
      axis.ticks = element_blank(),
      axis.title.y = element_text(face = "bold", size = base_size, vjust = 2),
      axis.title.x = element_text(face = "bold", size = base_size),
      strip.text = element_text(face = "bold", size = base_size * 0.9),
      strip.placement = "outside",
      legend.position = "bottom",
      legend.title = element_text(
        face = "bold", hjust = 0.5, vjust = 2, size = base_size),
      legend.margin = margin(t = 0, b = 0),
      legend.key.height = unit(0.5, "cm")
    )

  return(plot)

}

#' plot_gene_dropout
#'
#' Function to generate a scatter plot of gene dropout against gene abundance
#' for altered data.
#'
#' For every gene detected in at least one cell, dropout is the percentage of
#' cells in which the gene has a count of zero, and abundance is the mean
#' count across all cells (shown on a log1p scale). Only the data points are
#' drawn; no smoothed line or reference line is added. Points are colored by
#' gene group: mitochondrial, ribosomal, nuclear (the nuclear-retained genes
#' defined by `organism`) or other. A gene matching more than one group is
#' assigned in the order mitochondrial, ribosomal, nuclear.
#'
#' @param count_matrix Matrix or sparse Matrix of counts with genes in rows
#' and cells in columns.
#' @param base_size Numeric base font size for the plot.
#' @param organism String ("Hsap" or "Mmus") or a named list defining the
#' mitochondrial, ribosomal and nuclear genes, as accepted by
#' `simulate_counts()`.
#'
#' @return A `ggplot2` object.
#' @import ggplot2
#' @keywords internal
plot_gene_dropout <- function(
  count_matrix,
  base_size = 14,
  organism = "Hsap"
){
  n_cells <- ncol(count_matrix)
  has_names <- !is.null(rownames(count_matrix))
  gene_names <- if (has_names) {
    rownames(count_matrix)
  } else {
    as.character(seq_len(nrow(count_matrix)))
  }

  # Assign each gene to a group. Later assignments take precedence, so a gene
  # matching several groups is labelled mitochondrial > ribosomal > nuclear.
  gene_group <- rep("Other", length(gene_names))
  if (has_names) {
    gene_idx <- suppressWarnings(get_organism_indices(count_matrix, organism))
    gene_group[gene_names %in% gene_idx$nuclear] <- "Nuclear"
    gene_group[grepl(gene_idx$ribo_pattern, gene_names)] <- "Ribosomal"
    gene_group[grepl(gene_idx$mito_pattern, gene_names)] <- "Mitochondrial"
  }

  # Mean expression and dropout per gene. Detection is counted on the sparse
  # (count_matrix > 0) form to avoid building a dense zero matrix.
  gene_means <- Matrix::rowMeans(count_matrix)
  gene_detected <- Matrix::rowSums(count_matrix > 0)

  dropout_data <- data.frame(
    gene = gene_names,
    group = factor(
      gene_group,
      levels = c("Other", "Nuclear", "Ribosomal", "Mitochondrial")
    ),
    mean_expr = as.numeric(gene_means),
    dropout = 100 * (1 - as.numeric(gene_detected) / n_cells)
  )

  # Genes with no counts in any cell are uninformative
  dropout_data <- dropout_data[dropout_data$mean_expr > 0, , drop = FALSE]
  dropout_data$exp <- log1p(dropout_data$mean_expr)

  # Draw "Other" first so the highlighted gene groups sit on top
  dropout_data <- dropout_data[order(dropout_data$group), , drop = FALSE]

  plot <- ggplot2::ggplot(dropout_data,
                          aes(x = .data$exp,
                              y = .data$dropout,
                              color = .data$group)) +
    ggplot2::geom_point(alpha = 0.6, size = 0.7) +
    ggplot2::scale_color_manual(
      values = c(
        Other = "grey60",
        Nuclear = "#009E73",
        Ribosomal = "#0072B2",
        Mitochondrial = "#E69F00"
      ),
      drop = FALSE,
      guide = guide_legend(
        title.position = "top",
        nrow = 2,
        override.aes = list(size = 2.5, alpha = 1)
      )
    ) +
    ggplot2::labs(
      x = "Mean expression (log1p)", y = "% Dropout", color = "Gene group"
    ) +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.background = element_rect(fill = "#F5F5F5", color = NA),
      panel.grid.minor = element_blank(),
      axis.ticks = element_blank(),
      axis.title.y = element_text(face = "bold", size = base_size, vjust = 2),
      axis.title.x = element_text(face = "bold", size = base_size),
      legend.position = "bottom",
      legend.title = element_text(
        face = "bold", hjust = 0.5, vjust = 2, size = base_size),
      legend.margin = margin(t = 0, b = 0)
    )

  return(plot)
}

#' plot_unaltered_counts
#'
#' Function to generate a scatter plot of quality control metrics for unaltered
#' data.
#'
#' This function visualizes the distribution of features and proportions of
#' mitochondrial and ribosomal genes for unaltered cells. It provides a
#' reference plot to assess the original data's quality before any alterations.
#'
#' @param qc_summary A data frame containing the quality control summary for
#' cells.
#' @return A `ggplot2` object representing the scatter plot of quality control
#'  metrics for unaltered cells.
#' @importFrom ggplot2 ggplot aes geom_point facet_wrap scale_y_continuous
#'  labs theme_minimal
#' @importFrom dplyr select rename mutate filter bind_rows
#' @importFrom scales rescale
#' @keywords internal
plot_unaltered_counts <- function(
  qc_summary,
  base_size = 14
){

  # Isolate unaltered counts for visualizing QC metrics
  qc_summary_long_filtered <- qc_summary %>%
    tidyr::pivot_longer(
      cols = c(Original_Features, New_Features,
               Original_MitoProp, New_MitoProp,
               Original_RiboProp, New_RiboProp),
      names_to = c("State", ".value"),
      names_pattern = "(Original|New)_(.*)"
    ) %>%
    dplyr::mutate(
      State = factor(
        ifelse(
          .data$State == "Original", "Original", "Altered"
        ),
        levels = c("Original", "Altered")
      )
    ) %>%
    dplyr::rename(
      `Ribo. prop` = RiboProp
    ) %>%
    dplyr::filter(.data$State == "Original") %>%
    tidyr::pivot_longer(
      cols = c(Features, `Ribo. prop`),
      names_to = "X_Variable",
      values_to = "X_Value"
    )

  # Create scatter plot showing QC metric distribution
  plot <- ggplot2::ggplot(qc_summary_long_filtered,
                          aes(x = .data$X_Value, y = .data$MitoProp)) +
    ggplot2::geom_point(alpha = 0.7, size = 0.7, colour = "grey") +
    ggplot2::facet_wrap(~ X_Variable,
                        scales = "free_x",
                        strip.position = "bottom") +
    ggplot2::labs(x = NULL, y = "Mito. prop", color = "Damage score") +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.background = element_rect(fill = "#F5F5F5", color = NA),
      panel.grid.minor = element_blank(),
      axis.ticks = element_blank(),
      axis.title.y = element_text(face = "bold", size = base_size, vjust = 2),
      axis.title.x = element_text(face = "bold", size = base_size),
      strip.text = element_text(face = "bold", size = base_size * 0.9),
      strip.placement = "outside"
    )

  return(plot)
}

#' plot_ribosomal_penalty
#'
#' Function to generate a scatter plot of the simulated data focusing on
#' ribosomal proportion.
#'
#' This function visualizes the distribution of mitochondrial and ribosomal
#' proportion for cells with altered counts.
#'
#' @param qc_summary A data frame containing the quality control summary for
#' cells.
#' @param palette A character vector specifying the color gradient used for
#' coloring the damage levels.
#' @param target_damage Numeric vector specifying the target damage levels for
#' color scaling.
#'
#' @return A ggplot2 plot
#' @importFrom ggplot2 ggplot aes geom_point facet_wrap
#' @importFrom ggplot2 scale_y_continuous labs theme_minimal
#' @importFrom dplyr select rename mutate filter bind_rows
#' @importFrom tidyr pivot_longer
#' @importFrom scales rescale
#' @keywords internal
plot_ribosomal_penalty <- function(
  qc_summary,
  palette = c("grey", "#7023FD", "#E60006"),
  target_damage = c(0.5, 1),
  base_size = 14
){
  # Isolate altered counts for visualizing QC metrics
  altered_data <- qc_summary %>%
    tidyr::pivot_longer(
      cols = c(Original_MitoProp, New_MitoProp,
               Original_RiboProp, New_RiboProp),
      names_to = c("State", ".value"),
      names_pattern = "(Original|New)_(.*)"
    ) %>%
    dplyr::mutate(
      State = factor(ifelse(
        .data$State == "Original", "Original", "Altered"),
        levels = c("Original", "Altered")
      )
    ) %>%
    dplyr::rename(
      `Ribo. prop` = RiboProp
    ) %>%
    dplyr::filter(.data$State == "Altered")


  # Create scatter plot showing QC metric distribution
  plot <- ggplot2::ggplot(altered_data,
                                  aes(x = .data$`Ribo. prop`,
                                      y = .data$MitoProp,
                                      color = .data$Damaged_Level)) +
    ggplot2::geom_point(alpha = 0.7, size = 0.7) +
    ggplot2::scale_color_gradientn(
      colours = palette,
      values = scales::rescale(target_damage),
      guide = guide_colorbar(
        title.position = "top",
        barwidth = 10
      )
    ) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Ribo. prop", y = "Mito. prop", color = "Damage score") +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.background = element_rect(fill = "#F5F5F5", color = NA),
      panel.grid.minor = element_blank(),
      axis.ticks = element_blank(),
      axis.title.y = element_text(face = "bold", size = base_size, vjust = 2),
      axis.title.x = element_text(face = "bold", size = base_size),
      legend.position = "bottom",
      legend.title = element_text(
        face = "bold", hjust = 0.5, vjust = 2, size = base_size),
      legend.margin = margin(t = 0, b = 0),
      legend.key.height = unit(0.5, "cm")
    )

  return(plot)

}
