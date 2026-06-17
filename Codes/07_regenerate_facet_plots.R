# Create updated faceted plots from existing revised-analysis objects/tables.
# The RNA-seq pipeline is not rerun.

suppressPackageStartupMessages({
  library(DESeq2)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

run_id <- "20260616_183833"
object_dir <- file.path("Objects", "revised_analysis", run_id)
table_dir <- file.path("Tables", "revised_analysis", run_id)
plot_dir <- file.path("Plots", "revised_analysis", run_id)
out_dir <- file.path(plot_dir, "facet_updated_plots")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

figure_width <- 10
figure_height <- 5
x_limits <- c(-10, 10)
p_threshold <- 0.05

contrast_levels <- c(
  "ShortTermPD_vs_Control",
  "LongTermPD_vs_Control",
  "LongTermPD_vs_ShortTermPD"
)

contrast_labels <- c(
  "ShortTermPD_vs_Control" = "ShortTermPD vs Control",
  "LongTermPD_vs_Control" = "LongTermPD vs Control",
  "LongTermPD_vs_ShortTermPD" = "LongTermPD vs ShortTermPD"
)

status_levels <- c("Upregulated", "Downregulated", "Non-significant")
status_cols <- c(
  "Upregulated" = "#A33A3A",
  "Downregulated" = "#3156A3",
  "Non-significant" = "grey75"
)

group_cols <- c(
  "Control" = "#207245",
  "ShortTermPD" = "#3156A3",
  "LongTermPD" = "#A33A3A"
)

manifest <- tibble(
  plot_type = character(),
  cell_type = character(),
  file_path = character()
)

created_paths <- character()
readability_warnings <- character()

save_plot_pair <- function(plot, stem, plot_type, cell_type) {
  png_path <- file.path(out_dir, paste0(stem, ".png"))
  pdf_path <- file.path(out_dir, paste0(stem, ".pdf"))

  ggsave(png_path, plot, width = figure_width, height = figure_height, dpi = 300)
  ggsave(pdf_path, plot, width = figure_width, height = figure_height)

  created_paths <<- c(created_paths, png_path, pdf_path)
  manifest <<- bind_rows(
    manifest,
    tibble(plot_type = plot_type, cell_type = cell_type, file_path = c(png_path, pdf_path))
  )
}

read_deseq2_for_cell <- function(cell_type) {
  bind_rows(lapply(contrast_levels, function(contrast_name) {
    path <- file.path(table_dir, paste0("DESeq2_", cell_type, "_", contrast_name, ".csv"))
    if (!file.exists(path)) {
      stop("Missing DESeq2 result table: ", path, call. = FALSE)
    }

    read_csv(path, show_col_types = FALSE) %>%
      mutate(
        cell_type = cell_type,
        contrast_id = contrast_name,
        contrast = factor(contrast_labels[contrast_name], levels = unname(contrast_labels)),
        status = case_when(
          !is.na(padj) & padj < p_threshold & log2FoldChange > 0 ~ "Upregulated",
          !is.na(padj) & padj < p_threshold & log2FoldChange < 0 ~ "Downregulated",
          TRUE ~ "Non-significant"
        ),
        status = factor(status, levels = status_levels),
        neg_log10_pvalue = -log10(pvalue)
      )
  }))
}

read_deg_counts_for_cell <- function(cell_type) {
  bind_rows(lapply(contrast_levels, function(contrast_name) {
    path <- file.path(table_dir, paste0("DEG_counts_", cell_type, "_", contrast_name, ".csv"))
    if (!file.exists(path)) {
      stop("Missing DEG count table: ", path, call. = FALSE)
    }

    read_csv(path, show_col_types = FALSE) %>%
      mutate(
        cell_type = cell_type,
        contrast_id = contrast_name,
        contrast = factor(contrast_labels[contrast_name], levels = unname(contrast_labels)),
        status = recode(status, "Up" = "Upregulated", "Down" = "Downregulated", "NS" = "Non-significant"),
        status = factor(status, levels = status_levels)
      ) %>%
      filter(status %in% c("Upregulated", "Downregulated"))
  })) %>%
    complete(
      contrast,
      status = factor(c("Upregulated", "Downregulated"), levels = status_levels),
      fill = list(n = 0)
    )
}

make_volcano_facet <- function(cell_type) {
  volcano_tbl <- read_deseq2_for_cell(cell_type)

  label_tbl <- volcano_tbl %>%
    filter(status != "Non-significant", !is.na(gene_symbol), !is.na(padj), !is.na(log2FoldChange)) %>%
    group_by(contrast) %>%
    arrange(padj, desc(abs(log2FoldChange)), .by_group = TRUE) %>%
    slice_head(n = 8) %>%
    ungroup()

  extreme_tbl <- volcano_tbl %>%
    group_by(contrast) %>%
    summarise(
      n_left = sum(log2FoldChange < x_limits[1], na.rm = TRUE),
      n_right = sum(log2FoldChange > x_limits[2], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(n_left > 0 | n_right > 0)

  if (nrow(extreme_tbl) > 0) {
    readability_warnings <<- c(
      readability_warnings,
      paste0(
        cell_type,
        " volcano: values outside visible x range in ",
        paste0(extreme_tbl$contrast, " (left=", extreme_tbl$n_left, ", right=", extreme_tbl$n_right, ")", collapse = "; "),
        ". Values were visually clipped only by coord_cartesian."
      )
    )
  }

  ggplot(volcano_tbl, aes(log2FoldChange, neg_log10_pvalue, color = status)) +
    geom_point(alpha = 0.62, size = 0.75, na.rm = TRUE) +
    geom_hline(yintercept = -log10(p_threshold), linetype = 2, color = "grey45", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = 2, color = "grey45", linewidth = 0.3) +
    ggrepel::geom_text_repel(
      data = label_tbl,
      aes(label = gene_symbol),
      size = 2.4,
      max.overlaps = Inf,
      box.padding = 0.25,
      point.padding = 0.15,
      min.segment.length = 0,
      segment.size = 0.2,
      show.legend = FALSE
    ) +
    facet_wrap(~ contrast, nrow = 1) +
    coord_cartesian(xlim = x_limits) +
    scale_color_manual(values = status_cols, drop = FALSE) +
    labs(
      title = paste(cell_type, "volcano plots"),
      x = "log2 fold change",
      y = "-log10(p-value)",
      color = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0),
      strip.text = element_text(face = "bold", size = 10),
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 9)
    )
}

make_deg_barplot_facet <- function(cell_type) {
  deg_tbl <- read_deg_counts_for_cell(cell_type)

  ggplot(deg_tbl, aes(status, n, fill = status)) +
    geom_col(width = 0.62, alpha = 0.9) +
    geom_text(aes(label = n), vjust = -0.25, size = 3.2) +
    facet_wrap(~ contrast, nrow = 1) +
    scale_fill_manual(values = status_cols[c("Upregulated", "Downregulated")], drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
    labs(
      title = paste(cell_type, "DEG barplots"),
      x = NULL,
      y = "DEG count",
      fill = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0),
      strip.text = element_text(face = "bold", size = 10),
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      axis.title = element_text(size = 11),
      axis.text.x = element_text(size = 9)
    )
}

make_pca_facet <- function(dds, cell_type, title) {
  vsd <- vst(dds, blind = TRUE)
  mat <- assay(vsd)
  pca <- prcomp(t(mat), scale. = TRUE)
  explained <- (pca$sdev^2 / sum(pca$sdev^2)) * 100

  pca_df <- as.data.frame(pca$x) %>%
    tibble::rownames_to_column("sample_id") %>%
    left_join(
      as.data.frame(colData(dds)) %>%
        tibble::rownames_to_column("sample_id") %>%
        mutate(group2 = factor(group2, levels = c("Control", "ShortTermPD", "LongTermPD"))),
      by = "sample_id"
    )

  variance_df <- tibble(
    PC = factor(paste0("PC", seq_len(min(8, length(explained)))),
                levels = paste0("PC", seq_len(min(8, length(explained))))),
    Variance = explained[seq_len(min(8, length(explained)))]
  )

  p_var <- ggplot(variance_df, aes(PC, Variance, fill = PC)) +
    geom_col(width = 0.68, alpha = 0.85, show.legend = FALSE) +
    geom_text(aes(label = paste0(round(Variance, 1), "%")), vjust = -0.3, size = 3) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
    labs(x = "Principal components", y = "Explained variance (%)") +
    theme_bw(base_size = 10.5) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(size = 8)
    )

  scatter_plot <- function(x_pc, y_pc) {
    ggplot(pca_df, aes(.data[[x_pc]], .data[[y_pc]], color = group2)) +
      geom_point(size = 3, alpha = 0.9) +
      scale_color_manual(values = group_cols, drop = FALSE, name = "Group") +
      labs(
        x = paste0(x_pc, " (", round(explained[as.integer(sub("PC", "", x_pc))], 1), "%)"),
        y = paste0(y_pc, " (", round(explained[as.integer(sub("PC", "", y_pc))], 1), "%)")
      ) +
      theme_bw(base_size = 10.5) +
      theme(
        panel.grid.minor = element_blank(),
        legend.position = "bottom",
        axis.title = element_text(size = 10),
        axis.text = element_text(size = 8)
      )
  }

  p12 <- scatter_plot("PC1", "PC2")
  p13 <- scatter_plot("PC1", "PC3")
  p23 <- scatter_plot("PC2", "PC3")

  ((p_var | p12) / (p13 | p23)) +
    plot_annotation(title = title) &
    theme(plot.title = element_text(face = "bold", size = 14))
}

for (cell_type in c("HPMC", "HMEC1")) {
  volcano_plot <- make_volcano_facet(cell_type)
  save_plot_pair(
    volcano_plot,
    paste0("volcano_facet_", cell_type, "_xfixed"),
    "volcano_facet_xfixed",
    cell_type
  )

  deg_plot <- make_deg_barplot_facet(cell_type)
  save_plot_pair(
    deg_plot,
    paste0("DEG_barplot_facet_", cell_type),
    "DEG_barplot_facet",
    cell_type
  )
}

dds_all <- readRDS(file.path(object_dir, "dds_all_revised_for_pca_ssgsea.rds"))
dds_hpmc <- readRDS(file.path(object_dir, "dds_hpmc_revised.rds"))
dds_hmec1 <- readRDS(file.path(object_dir, "dds_hmec1_revised.rds"))

pca_specs <- list(
  list(cell_type = "all", stem = "PCA_facet_all_retained_samples", title = "PCA: all retained samples", dds = dds_all),
  list(cell_type = "HPMC", stem = "PCA_facet_HPMC", title = "PCA: HPMC retained samples", dds = dds_hpmc),
  list(cell_type = "HMEC1", stem = "PCA_facet_HMEC1", title = "PCA: HMEC1 retained samples", dds = dds_hmec1)
)

pca_created_paths <- character()

for (spec in pca_specs) {
  pca_plot <- make_pca_facet(spec$dds, spec$cell_type, spec$title)
  before <- created_paths
  save_plot_pair(pca_plot, spec$stem, "PCA_facet", spec$cell_type)
  pca_created_paths <- c(pca_created_paths, setdiff(created_paths, before))
}

manifest_path <- file.path(out_dir, "updated_facet_plot_manifest.csv")
write_csv(manifest, manifest_path)
created_paths <- c(created_paths, manifest_path)

stopifnot(all(file.exists(created_paths)))

cat("\nFACET UPDATED PLOTS COMPLETE\n")
cat("Created file paths:\n")
cat(paste(created_paths, collapse = "\n"), "\n")
cat("\nVolcano X-axis confirmation: all volcano facets use coord_cartesian(xlim = c(-10, 10)).\n")
cat("Figure size confirmation: all PNG/PDF figures saved with width = 10 and height = 5.\n")
cat("\nNewly created PCA facet file paths:\n")
cat(paste(pca_created_paths, collapse = "\n"), "\n")
cat("PCA output folder confirmation: ", out_dir, "\n", sep = "")
cat("PCA size confirmation: width = 10 and height = 5 were used.\n")

if (length(readability_warnings) == 0) {
  cat("Warnings/readability issues: none.\n")
} else {
  cat("Warnings/readability issues:\n")
  cat(paste(unique(readability_warnings), collapse = "\n"), "\n")
}
