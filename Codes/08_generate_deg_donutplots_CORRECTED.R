# Corrected DEG donut plots with explicit Up/Down mapping and validation.
# Uses existing revised DEG count tables only; RNA-seq analysis is not rerun.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

run_id <- "20260616_183833"
input_path <- file.path("Tables", "revised_analysis", run_id, "DEG_counts_all_contrasts.csv")
out_dir <- file.path("Plots", "revised_analysis", run_id, "facet_updated_plots", "donutplots_updated")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

figure_width <- 10
figure_height <- 5

contrast_levels_raw <- c(
  "ShortTermPD_vs_Control",
  "LongTermPD_vs_Control",
  "LongTermPD_vs_ShortTermPD"
)

contrast_labels <- c(
  "ShortTermPD_vs_Control" = "ShortTermPD vs Control",
  "LongTermPD_vs_Control" = "LongTermPD vs Control",
  "LongTermPD_vs_ShortTermPD" = "LongTermPD vs ShortTermPD"
)

direction_levels <- c("Upregulated", "Downregulated")
direction_colors <- c(
  "Upregulated" = "#A33A3A",
  "Downregulated" = "#3156A3"
)

expected_table <- tibble::tribble(
  ~cell_type, ~contrast, ~direction, ~n,
  "HPMC",  "ShortTermPD vs Control",    "Upregulated",   453,
  "HPMC",  "ShortTermPD vs Control",    "Downregulated", 432,
  "HPMC",  "LongTermPD vs Control",     "Upregulated",   365,
  "HPMC",  "LongTermPD vs Control",     "Downregulated", 572,
  "HPMC",  "LongTermPD vs ShortTermPD", "Upregulated",   81,
  "HPMC",  "LongTermPD vs ShortTermPD", "Downregulated", 110,
  "HMEC1", "ShortTermPD vs Control",    "Upregulated",   170,
  "HMEC1", "ShortTermPD vs Control",    "Downregulated", 267,
  "HMEC1", "LongTermPD vs Control",     "Upregulated",   188,
  "HMEC1", "LongTermPD vs Control",     "Downregulated", 199,
  "HMEC1", "LongTermPD vs ShortTermPD", "Upregulated",   24,
  "HMEC1", "LongTermPD vs ShortTermPD", "Downregulated", 2
) %>%
  mutate(
    contrast = factor(contrast, levels = unname(contrast_labels)),
    direction = factor(direction, levels = direction_levels)
  ) %>%
  arrange(cell_type, contrast, direction)

deg_counts <- read_csv(input_path, show_col_types = FALSE)

plot_df <- deg_counts %>%
  transmute(
    cell_type,
    contrast_raw = contrast,
    contrast = factor(unname(contrast_labels[contrast]), levels = unname(contrast_labels)),
    status_original = status,
    direction = case_when(
      status %in% c("Up", "Upregulated") ~ "Upregulated",
      status %in% c("Down", "Downregulated") ~ "Downregulated",
      TRUE ~ NA_character_
    ),
    n = as.integer(n)
  ) %>%
  filter(!is.na(direction)) %>%
  mutate(direction = factor(direction, levels = direction_levels)) %>%
  arrange(cell_type, contrast, direction)

validation_values <- plot_df %>%
  transmute(
    cell_type,
    contrast = as.character(contrast),
    direction = as.character(direction),
    n = as.integer(n)
  ) %>%
  arrange(cell_type, contrast, direction)

expected_validation_values <- expected_table %>%
  transmute(
    cell_type,
    contrast = as.character(contrast),
    direction = as.character(direction),
    n = as.integer(n)
  ) %>%
  arrange(cell_type, contrast, direction)

stopifnot(identical(validation_values, expected_validation_values))
stopifnot(!any(plot_df$status_original %in% c("NS", "Non-significant")))

plot_df <- plot_df %>%
  group_by(cell_type, contrast) %>%
  arrange(direction, .by_group = TRUE) %>%
  mutate(
    total = sum(n),
    fraction = n / total,
    ymax = cumsum(fraction),
    ymin = lag(ymax, default = 0),
    label_y = (ymin + ymax) / 2,
    label_x = 2.0,
    label = as.character(n)
  ) %>%
  ungroup()

validation_path <- file.path(out_dir, "donutplot_CORRECTED_validation_table.csv")
write_csv(
  plot_df %>%
    select(cell_type, contrast, status_original, direction, n, fraction, ymin, ymax, label_y),
  validation_path
)

make_corrected_donut <- function(cell_type_value) {
  cell_df <- plot_df %>%
    filter(cell_type == cell_type_value)

  ggplot(cell_df) +
    geom_rect(
      aes(
        ymin = ymin,
        ymax = ymax,
        xmin = 1.5,
        xmax = 2.5,
        fill = direction
      ),
      color = "white",
      linewidth = 0.6
    ) +
    geom_label(
      aes(
        x = label_x,
        y = label_y,
        label = label
      ),
      fill = "white",
      color = "black",
      linewidth = 0.4,
      size = 4,
      fontface = "bold",
      show.legend = FALSE
    ) +
    coord_polar(theta = "y", clip = "off") +
    xlim(c(0.5, 2.6)) +
    facet_wrap(~ contrast, nrow = 1) +
    scale_fill_manual(
      values = direction_colors,
      breaks = direction_levels,
      drop = FALSE
    ) +
    labs(
      title = paste(cell_type_value, "DEG donut plots"),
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

created_paths <- character()

for (cell_type_value in c("HPMC", "HMEC1")) {
  p <- make_corrected_donut(cell_type_value)
  png_path <- file.path(out_dir, paste0("DEG_donutplot_facet_", cell_type_value, "_CORRECTED.png"))
  pdf_path <- file.path(out_dir, paste0("DEG_donutplot_facet_", cell_type_value, "_CORRECTED.pdf"))

  ggsave(png_path, p, width = figure_width, height = figure_height, dpi = 300)
  ggsave(pdf_path, p, width = figure_width, height = figure_height)

  created_paths <- c(created_paths, png_path, pdf_path)
}

stopifnot(all(file.exists(created_paths)))

cat("\nCORRECTED DEG DONUT PLOTS COMPLETE\n")
cat("Validated plotting table:\n")
print(
  plot_df %>%
    select(cell_type, contrast, status_original, direction, n, fraction, ymin, ymax, label_y),
  n = Inf
)
cat("\nColor confirmation: Upregulated is red (#A33A3A).\n")
cat("Color confirmation: Downregulated is blue (#3156A3).\n")
cat("Value confirmation: all values match the expected DEG counts before plotting.\n")
cat("NS / Non-significant confirmation: excluded completely before plotting.\n")
cat("Output paths:\n")
cat(paste(c(created_paths, validation_path), collapse = "\n"), "\n")
