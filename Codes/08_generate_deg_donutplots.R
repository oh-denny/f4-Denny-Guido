# Generate faceted DEG donut plots from existing revised DEG count tables.
# The RNA-seq pipeline is not rerun.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

run_id <- "20260616_183833"
table_dir <- file.path("Tables", "revised_analysis", run_id)
out_dir <- file.path("Plots", "revised_analysis", run_id, "facet_updated_plots", "donutplots_updated")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

figure_width <- 10
figure_height <- 5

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

status_levels <- c("Upregulated", "Downregulated")
status_cols <- c(
  "Upregulated" = "#A33A3A",
  "Downregulated" = "#3156A3"
)

manifest <- tibble(
  plot_type = character(),
  cell_type = character(),
  file_path = character()
)

created_paths <- character()
warnings_text <- character()

deg_counts_all <- read_csv(file.path(table_dir, "DEG_counts_all_contrasts.csv"), show_col_types = FALSE)

read_deg_counts_for_cell <- function(cell_type) {
  deg_counts_all %>%
    filter(cell_type == !!cell_type) %>%
    mutate(
      contrast = factor(contrast_labels[contrast], levels = unname(contrast_labels)),
      status = recode(status, "Up" = "Upregulated", "Down" = "Downregulated", "NS" = "Non-significant")
    ) %>%
    filter(status %in% status_levels) %>%
    mutate(status = factor(status, levels = status_levels)) %>%
    arrange(contrast, status)
}

prepare_donut_data <- function(deg_tbl) {
  deg_tbl %>%
    group_by(cell_type, contrast) %>%
    mutate(
      total = sum(n),
      fraction = n / total,
      ymax = cumsum(fraction),
      ymin = lag(ymax, default = 0),
      label_y = (ymin + ymax) / 2,
      label = as.character(n)
    ) %>%
    ungroup()
}

make_donut_plot <- function(cell_type) {
  donut_tbl <- read_deg_counts_for_cell(cell_type) %>%
    prepare_donut_data()

  if (!identical(sort(unique(as.character(donut_tbl$status))), sort(status_levels))) {
    warnings_text <<- c(warnings_text, paste(cell_type, "did not contain both Upregulated and Downregulated categories."))
  }

  ggplot(donut_tbl, aes(x = 2, y = fraction, fill = status)) +
    geom_col(width = 1, color = "white", linewidth = 0.6) +
    geom_text(
      aes(y = label_y, label = label),
      x = 2,
      color = "white",
      fontface = "bold",
      size = 4,
      position = position_identity(),
      show.legend = FALSE
    ) +
    coord_polar(theta = "y") +
    xlim(c(0.5, 2.5)) +
    facet_wrap(~ contrast, nrow = 1) +
    scale_fill_manual(values = status_cols, drop = FALSE) +
    labs(
      title = paste(cell_type, "DEG donut plots"),
      fill = NULL
    ) +
    theme_void(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0),
      strip.text = element_text(face = "bold", size = 10),
      legend.position = "bottom",
      legend.text = element_text(size = 10),
      panel.background = element_blank(),
      panel.grid = element_blank()
    )
}

prepare_geomlabel_data <- function(deg_tbl) {
  deg_tbl %>%
    group_by(cell_type, contrast) %>%
    mutate(
      total = sum(n),
      fraction = n / total,
      ymax = cumsum(fraction),
      ymin = lag(ymax, default = 0),
      label_y = (ymin + ymax) / 2,
      label_x = 2.34,
      label = as.character(n)
    ) %>%
    ungroup()
}

make_donut_plot_geomlabel <- function(cell_type) {
  donut_tbl <- read_deg_counts_for_cell(cell_type) %>%
    prepare_geomlabel_data()

  if (!identical(sort(unique(as.character(donut_tbl$status))), sort(status_levels))) {
    warnings_text <<- c(warnings_text, paste(cell_type, "did not contain both Upregulated and Downregulated categories."))
  }

  ggplot(donut_tbl, aes(x = 2, y = fraction, fill = status)) +
    geom_col(width = 1, color = "white", linewidth = 0.6) +
    geom_label(
      aes(x = label_x, y = label_y, label = label),
      inherit.aes = FALSE,
      fill = "white",
      color = "black",
      linewidth = 0.4,
      size = 4,
      fontface = "bold",
      show.legend = FALSE
    ) +
    coord_polar(theta = "y", clip = "off") +
    xlim(c(0.8, 2.55)) +
    facet_wrap(~ contrast, nrow = 1) +
    scale_fill_manual(values = status_cols, drop = FALSE) +
    labs(
      title = paste(cell_type, "DEG donut plots"),
      fill = NULL
    ) +
    theme_void(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0),
      strip.text = element_text(face = "bold", size = 10),
      legend.position = "bottom",
      legend.text = element_text(size = 10),
      panel.background = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(10, 18, 10, 18)
    )
}

make_donut_plot_referenceStyle_geomlabel <- function(cell_type) {
  donut_tbl <- read_deg_counts_for_cell(cell_type) %>%
    prepare_geomlabel_data() %>%
    mutate(label_x = 2)

  if (!identical(sort(unique(as.character(donut_tbl$status))), sort(status_levels))) {
    warnings_text <<- c(warnings_text, paste(cell_type, "did not contain both Upregulated and Downregulated categories."))
  }

  ggplot(donut_tbl, aes(x = 2, y = fraction, fill = status)) +
    geom_col(width = 1, color = "white", linewidth = 0.6) +
    geom_label(
      aes(x = label_x, y = label_y, label = label),
      inherit.aes = FALSE,
      fill = "white",
      color = "black",
      linewidth = 0.4,
      size = 4,
      fontface = "bold",
      show.legend = FALSE
    ) +
    coord_polar(theta = "y", clip = "off") +
    xlim(c(0.5, 2.5)) +
    facet_wrap(~ contrast, nrow = 1) +
    scale_fill_manual(values = status_cols, drop = FALSE) +
    labs(
      title = paste(cell_type, "DEG donut plots"),
      fill = NULL
    ) +
    theme_void(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0),
      strip.text = element_text(face = "bold", size = 10),
      legend.position = "bottom",
      legend.text = element_text(size = 10),
      panel.background = element_blank(),
      panel.grid = element_blank()
    )
}

make_donut_plot_geomlabel_bighole <- function(cell_type) {
  donut_tbl <- read_deg_counts_for_cell(cell_type) %>%
    prepare_geomlabel_data()

  if (!identical(sort(unique(as.character(donut_tbl$status))), sort(status_levels))) {
    warnings_text <<- c(warnings_text, paste(cell_type, "did not contain both Upregulated and Downregulated categories."))
  }

  ggplot(donut_tbl, aes(x = 2, y = fraction, fill = status)) +
    geom_col(width = 0.62, color = "white", linewidth = 0.7) +
    geom_label(
      aes(x = 2.25, y = label_y, label = label),
      inherit.aes = FALSE,
      fill = "white",
      color = "black",
      linewidth = 0.4,
      size = 4,
      fontface = "bold",
      show.legend = FALSE
    ) +
    coord_polar(theta = "y", clip = "off") +
    xlim(c(1.35, 2.45)) +
    facet_wrap(~ contrast, nrow = 1) +
    scale_fill_manual(values = status_cols, drop = FALSE) +
    labs(
      title = paste(cell_type, "DEG donut plots"),
      fill = NULL
    ) +
    theme_void(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0),
      strip.text = element_text(face = "bold", size = 14),
      legend.position = "bottom",
      legend.text = element_text(size = 10),
      panel.background = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(10, 18, 10, 18)
    )
}

make_donut_plot_geomlabel_thinring <- function(cell_type) {
  donut_tbl <- read_deg_counts_for_cell(cell_type) %>%
    prepare_geomlabel_data()

  if (!identical(sort(unique(as.character(donut_tbl$status))), sort(status_levels))) {
    warnings_text <<- c(warnings_text, paste(cell_type, "did not contain both Upregulated and Downregulated categories."))
  }

  ggplot(donut_tbl, aes(x = 2, y = fraction, fill = status)) +
    geom_col(width = 0.42, color = "white", linewidth = 0.7) +
    geom_label(
      aes(x = 2.20, y = label_y, label = label),
      inherit.aes = FALSE,
      fill = "white",
      color = "black",
      linewidth = 0.4,
      size = 4,
      fontface = "bold",
      show.legend = FALSE
    ) +
    coord_polar(theta = "y", clip = "off") +
    xlim(c(1.58, 2.42)) +
    facet_wrap(~ contrast, nrow = 1) +
    scale_fill_manual(values = status_cols, drop = FALSE) +
    labs(
      title = paste(cell_type, "DEG donut plots"),
      fill = NULL
    ) +
    theme_void(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0),
      strip.text = element_text(face = "bold", size = 14),
      legend.position = "bottom",
      legend.text = element_text(size = 10),
      panel.background = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(10, 18, 10, 18)
    )
}

make_donut_plot_geomlabel_thinring_v2 <- function(cell_type) {
  inner_radius <- 1.75
  outer_radius <- 2.05
  label_radius <- 2.18

  donut_tbl <- read_deg_counts_for_cell(cell_type) %>%
    prepare_donut_data()

  if (!identical(sort(unique(as.character(donut_tbl$status))), sort(status_levels))) {
    warnings_text <<- c(warnings_text, paste(cell_type, "did not contain both Upregulated and Downregulated categories."))
  }

  ggplot(donut_tbl) +
    geom_rect(
      aes(
        ymin = ymin,
        ymax = ymax,
        xmin = inner_radius,
        xmax = outer_radius,
        fill = status
      ),
      color = "white",
      linewidth = 0.7
    ) +
    geom_label(
      aes(
        x = label_radius,
        y = label_y,
        label = n
      ),
      fill = "white",
      color = "black",
      linewidth = 0.4,
      size = 4,
      fontface = "bold",
      show.legend = FALSE
    ) +
    coord_polar(theta = "y", clip = "off") +
    xlim(c(0, 2.35)) +
    facet_wrap(~ contrast, nrow = 1) +
    scale_fill_manual(values = status_cols, drop = FALSE) +
    labs(
      title = paste(cell_type, "DEG donut plots"),
      fill = NULL
    ) +
    theme_void(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0),
      strip.text = element_text(face = "bold", size = 14),
      legend.position = "bottom",
      legend.text = element_text(size = 10),
      panel.background = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(10, 18, 10, 18)
    )
}

save_plot_pair <- function(plot, stem, cell_type) {
  png_path <- file.path(out_dir, paste0(stem, ".png"))
  pdf_path <- file.path(out_dir, paste0(stem, ".pdf"))

  ggsave(png_path, plot, width = figure_width, height = figure_height, dpi = 300)
  ggsave(pdf_path, plot, width = figure_width, height = figure_height)

  created_paths <<- c(created_paths, png_path, pdf_path)
  manifest <<- bind_rows(
    manifest,
    tibble(
      plot_type = "DEG_donutplot_facet",
      cell_type = cell_type,
      file_path = c(png_path, pdf_path)
    )
  )
}

label_positions <- bind_rows(lapply(c("HPMC", "HMEC1"), function(cell_type) {
  read_deg_counts_for_cell(cell_type) %>%
    prepare_donut_data()
})) %>%
  select(cell_type, contrast, status, n, fraction, ymin, ymax, label_y)

expected_labels <- tibble::tribble(
  ~cell_type, ~contrast, ~status, ~n,
  "HPMC", "ShortTermPD vs Control", "Upregulated", 453,
  "HPMC", "ShortTermPD vs Control", "Downregulated", 432,
  "HPMC", "LongTermPD vs Control", "Upregulated", 365,
  "HPMC", "LongTermPD vs Control", "Downregulated", 572,
  "HPMC", "LongTermPD vs ShortTermPD", "Upregulated", 81,
  "HPMC", "LongTermPD vs ShortTermPD", "Downregulated", 110,
  "HMEC1", "ShortTermPD vs Control", "Upregulated", 170,
  "HMEC1", "ShortTermPD vs Control", "Downregulated", 267,
  "HMEC1", "LongTermPD vs Control", "Upregulated", 188,
  "HMEC1", "LongTermPD vs Control", "Downregulated", 199,
  "HMEC1", "LongTermPD vs ShortTermPD", "Upregulated", 24,
  "HMEC1", "LongTermPD vs ShortTermPD", "Downregulated", 2
)

validation_tbl <- label_positions %>%
  mutate(
    contrast = as.character(contrast),
    status = as.character(status)
  ) %>%
  select(cell_type, contrast, status, n) %>%
  arrange(cell_type, contrast, status)

expected_validation_tbl <- expected_labels %>%
  arrange(cell_type, contrast, status)

stopifnot(identical(validation_tbl, expected_validation_tbl))

label_positions_path <- file.path(out_dir, "donutplot_label_positions.csv")
write_csv(label_positions, label_positions_path)

geomlabel_positions <- bind_rows(lapply(c("HPMC", "HMEC1"), function(cell_type) {
  read_deg_counts_for_cell(cell_type) %>%
    prepare_geomlabel_data()
})) %>%
  select(cell_type, contrast, status, n, fraction, ymin, ymax, label_y, label_x)

geomlabel_positions_path <- file.path(out_dir, "donutplot_geomlabel_positions.csv")
write_csv(geomlabel_positions, geomlabel_positions_path)

cat("\nDONUTPLOT LABEL POSITION TABLE\n")
print(label_positions, n = Inf)

for (cell_type in c("HPMC", "HMEC1")) {
  donut_plot <- make_donut_plot(cell_type)
  save_plot_pair(donut_plot, paste0("DEG_donutplot_facet_", cell_type, "_labels_fixed"), cell_type)

  donut_plot_geomlabel <- make_donut_plot_geomlabel(cell_type)
  save_plot_pair(donut_plot_geomlabel, paste0("DEG_donutplot_facet_", cell_type, "_geomlabel"), cell_type)

  donut_plot_referenceStyle_geomlabel <- make_donut_plot_referenceStyle_geomlabel(cell_type)
  save_plot_pair(donut_plot_referenceStyle_geomlabel, paste0("DEG_donutplot_facet_", cell_type, "_referenceStyle_geomlabel"), cell_type)

  donut_plot_geomlabel_bighole <- make_donut_plot_geomlabel_bighole(cell_type)
  save_plot_pair(donut_plot_geomlabel_bighole, paste0("DEG_donutplot_facet_", cell_type, "_geomlabel_bighole"), cell_type)

  donut_plot_geomlabel_thinring <- make_donut_plot_geomlabel_thinring(cell_type)
  save_plot_pair(donut_plot_geomlabel_thinring, paste0("DEG_donutplot_facet_", cell_type, "_geomlabel_thinring"), cell_type)

  donut_plot_geomlabel_thinring_v2 <- make_donut_plot_geomlabel_thinring_v2(cell_type)
  save_plot_pair(donut_plot_geomlabel_thinring_v2, paste0("DEG_donutplot_facet_", cell_type, "_geomlabel_thinring_v2"), cell_type)
}

manifest_path <- file.path(out_dir, "updated_donutplot_manifest.csv")
write_csv(manifest, manifest_path)
created_paths <- c(created_paths, manifest_path, label_positions_path, geomlabel_positions_path)

stopifnot(all(file.exists(created_paths)))

cat("\nDEG DONUT PLOTS COMPLETE\n")
cat("Category confirmation: only Upregulated and Downregulated categories were used.\n")
cat("Exclusion confirmation: Non-significant / NS categories were excluded before plotting.\n")
cat("Label confirmation: labels were generated from the matched status and n columns after validating against the expected DEG counts.\n")
cat("geom_label confirmation: corrected _geomlabel plots use geom_label with white fill, black text, and black label borders.\n")
cat("Reference-style confirmation: _referenceStyle_geomlabel plots preserve the labels_fixed reference geometry/theme and replace only the numeric labels with geom_label.\n")
cat("Manual label adjustment for reference style: label x position set to 2.00 to match the original ring-centered label placement.\n")
cat("Plotting-area confirmation: geom_label positions use manual label_x values within xlim(c(0.8, 2.55)).\n")
cat("Big-hole confirmation: _geomlabel_bighole plots use geom_col(width = 0.62) and xlim(c(1.35, 2.45)) to enlarge the donut hole.\n")
cat("Facet strip confirmation: _geomlabel_bighole plots use strip.text size = 14 with bold face.\n")
cat("Manual label adjustment for bighole: label x position set to 2.25 inside each facet panel.\n")
cat("Thin-ring confirmation: _geomlabel_thinring plots use geom_col(width = 0.42) and xlim(c(1.58, 2.42)) to reduce ring thickness and enlarge the inner hole further.\n")
cat("Manual label adjustment for thinring: label x position set to 2.20 inside each facet panel.\n")
cat("Thin-ring v2 confirmation: _geomlabel_thinring_v2 plots use geom_rect instead of geom_col.\n")
cat("Thin-ring v2 radii: inner_radius = 1.75, outer_radius = 2.05, label_radius = 2.18.\n")
cat("Generated donut plot paths:\n")
cat(paste(created_paths, collapse = "\n"), "\n")

if (length(warnings_text) == 0) {
  cat("Warnings about label overlap or repel adjustment: none from script-level checks.\n")
} else {
  cat("Warnings about label overlap or repel adjustment:\n")
  cat(paste(unique(warnings_text), collapse = "\n"), "\n")
}
