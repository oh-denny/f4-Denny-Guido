# Regenerate revised-analysis volcano plots with fixed x-axis limits.
# Uses existing DESeq2 result tables only; does not rerun RNA-seq analysis.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

run_id <- "20260616_183833"
table_dir <- file.path("Tables", "revised_analysis", run_id)
plot_dir <- file.path("Plots", "revised_analysis", run_id)

x_limits <- c(-10, 10)
p_threshold <- 0.05

contrast_specs <- tibble::tribble(
  ~cell_type, ~contrast, ~title,
  "HPMC", "ShortTermPD_vs_Control", "ShortTermPD vs Control",
  "HPMC", "LongTermPD_vs_Control", "LongTermPD vs Control",
  "HPMC", "LongTermPD_vs_ShortTermPD", "LongTermPD vs ShortTermPD",
  "HMEC1", "ShortTermPD_vs_Control", "ShortTermPD vs Control",
  "HMEC1", "LongTermPD_vs_Control", "LongTermPD vs Control",
  "HMEC1", "LongTermPD_vs_ShortTermPD", "LongTermPD vs ShortTermPD"
)

new_paths <- character()
warnings_tbl <- tibble(
  cell_type = character(),
  contrast = character(),
  min_log2FoldChange = numeric(),
  max_log2FoldChange = numeric(),
  n_points_left_of_visible_range = integer(),
  n_points_right_of_visible_range = integer()
)

read_result <- function(cell_type, contrast) {
  path <- file.path(table_dir, paste0("DESeq2_", cell_type, "_", contrast, ".csv"))
  if (!file.exists(path)) {
    stop("Missing DESeq2 table: ", path, call. = FALSE)
  }
  read_csv(path, show_col_types = FALSE)
}

make_volcano <- function(res_tbl, cell_type, contrast, title) {
  plot_tbl <- res_tbl %>%
    mutate(
      status = case_when(
        !is.na(padj) & padj < p_threshold & log2FoldChange > 0 ~ "Upregulated",
        !is.na(padj) & padj < p_threshold & log2FoldChange < 0 ~ "Downregulated",
        TRUE ~ "Non-significant"
      ),
      neg_log10_pvalue = -log10(pvalue)
    )

  label_tbl <- plot_tbl %>%
    filter(status != "Non-significant", !is.na(gene_symbol), !is.na(padj), !is.na(log2FoldChange)) %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    slice_head(n = 15)

  ggplot(plot_tbl, aes(log2FoldChange, neg_log10_pvalue, color = status)) +
    geom_point(alpha = 0.65, size = 1.15, na.rm = TRUE) +
    geom_hline(yintercept = -log10(p_threshold), linetype = 2, color = "grey45", linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = 2, color = "grey45", linewidth = 0.35) +
    ggrepel::geom_text_repel(
      data = label_tbl,
      aes(label = gene_symbol),
      size = 3,
      max.overlaps = Inf,
      box.padding = 0.35,
      point.padding = 0.25,
      min.segment.length = 0,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = c(
        "Downregulated" = "#3156A3",
        "Non-significant" = "grey75",
        "Upregulated" = "#A33A3A"
      ),
      breaks = c("Upregulated", "Downregulated", "Non-significant")
    ) +
    coord_cartesian(xlim = x_limits) +
    labs(
      title = paste(cell_type, title),
      x = "log2 fold change",
      y = "-log10(p-value)",
      color = NULL
    ) +
    theme_test(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      legend.position = "bottom"
    )
}

plots_by_cell <- list(HPMC = list(), HMEC1 = list())

for (i in seq_len(nrow(contrast_specs))) {
  spec <- contrast_specs[i, ]
  res_tbl <- read_result(spec$cell_type, spec$contrast)

  warnings_tbl <- bind_rows(
    warnings_tbl,
    tibble(
      cell_type = spec$cell_type,
      contrast = spec$contrast,
      min_log2FoldChange = min(res_tbl$log2FoldChange, na.rm = TRUE),
      max_log2FoldChange = max(res_tbl$log2FoldChange, na.rm = TRUE),
      n_points_left_of_visible_range = sum(res_tbl$log2FoldChange < x_limits[1], na.rm = TRUE),
      n_points_right_of_visible_range = sum(res_tbl$log2FoldChange > x_limits[2], na.rm = TRUE)
    )
  )

  p <- make_volcano(res_tbl, spec$cell_type, spec$contrast, spec$title)
  plots_by_cell[[spec$cell_type]][[spec$contrast]] <- p

  stem <- paste0("volcano_", spec$cell_type, "_", spec$contrast, "_xfixed")
  png_path <- file.path(plot_dir, paste0(stem, ".png"))
  pdf_path <- file.path(plot_dir, paste0(stem, ".pdf"))

  ggsave(png_path, p, width = 8, height = 6, dpi = 300)
  ggsave(pdf_path, p, width = 8, height = 6)

  new_paths <- c(new_paths, png_path, pdf_path)
}

for (cell_type in names(plots_by_cell)) {
  panel <- wrap_plots(plots_by_cell[[cell_type]], ncol = 1, guides = "collect") &
    theme(legend.position = "bottom")

  png_path <- file.path(plot_dir, paste0("volcano_panel_", cell_type, "_xfixed.png"))
  pdf_path <- file.path(plot_dir, paste0("volcano_panel_", cell_type, "_xfixed.pdf"))

  ggsave(png_path, panel, width = 8.5, height = 14, dpi = 300)
  ggsave(pdf_path, panel, width = 8.5, height = 14)

  new_paths <- c(new_paths, png_path, pdf_path)
}

stopifnot(all(file.exists(new_paths)))

cat("\nVOLCANO REGENERATION COMPLETE\n")
cat("New volcano plot paths:\n")
cat(paste(new_paths, collapse = "\n"), "\n")
cat("\nX-axis confirmation: all regenerated plots use coord_cartesian(xlim = c(-10, 10)).\n")

extreme_tbl <- warnings_tbl %>%
  filter(n_points_left_of_visible_range > 0 | n_points_right_of_visible_range > 0)

if (nrow(extreme_tbl) == 0) {
  cat("Extreme-value warnings: none; no log2 fold-change values exceeded the visible x-axis range.\n")
} else {
  cat("Extreme-value warnings: some log2 fold-change values exceed the visible x-axis range and are clipped visually only:\n")
  print(extreme_tbl, n = Inf)
}

