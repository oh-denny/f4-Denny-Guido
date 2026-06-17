# Organize revised ExpandPD analysis outputs into a report-ready structure.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(openxlsx)
})

run_id <- "20260616_183833"

source_object_dir <- file.path("Objects", "revised_analysis", run_id)
source_plot_dir <- file.path("Plots", "revised_analysis", run_id)
source_table_dir <- file.path("Tables", "revised_analysis", run_id)

results_dir <- file.path("Results", "revised_analysis", run_id)

dirs <- c(
  file.path(results_dir, "00_README"),
  file.path(results_dir, "01_QC_PCA"),
  file.path(results_dir, "02_Differential_expression", "HPMC"),
  file.path(results_dir, "02_Differential_expression", "HMEC1"),
  file.path(results_dir, "03_Heatmaps", "HPMC"),
  file.path(results_dir, "03_Heatmaps", "HMEC1"),
  file.path(results_dir, "04_ssGSEA"),
  file.path(results_dir, "05_Focused_ExpandPD_targets"),
  file.path(results_dir, "06_Report_ready_figures"),
  file.path(results_dir, "07_Tables"),
  file.path(results_dir, "07_Tables", "DESeq2_results"),
  file.path(results_dir, "07_Tables", "DEG_counts"),
  file.path(results_dir, "07_Tables", "ssGSEA"),
  file.path(results_dir, "07_Tables", "focused_targets"),
  file.path(results_dir, "08_Supplementary_files")
)

invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

manifest <- tibble(
  file_name = character(),
  original_path = character(),
  organized_path = character(),
  category = character(),
  file_type = character()
)

file_type <- function(path) {
  ext <- tools::file_ext(path)
  ifelse(ext == "", "no_extension", ext)
}

copy_one <- function(source, destination_dir, category, destination_name = basename(source)) {
  if (!file.exists(source)) {
    stop("Missing source file: ", source, call. = FALSE)
  }

  destination <- file.path(destination_dir, destination_name)
  ok <- file.copy(source, destination, overwrite = TRUE, copy.mode = FALSE, copy.date = FALSE)
  if (!ok || !file.exists(destination)) {
    stop("Failed to copy file to: ", destination, call. = FALSE)
  }

  manifest <<- bind_rows(
    manifest,
    tibble(
      file_name = basename(destination),
      original_path = source,
      organized_path = destination,
      category = category,
      file_type = file_type(destination)
    )
  )

  destination
}

copy_named <- function(file_names, source_dir, destination_dir, category) {
  vapply(
    file_names,
    function(file_name) copy_one(file.path(source_dir, file_name), destination_dir, category),
    character(1)
  )
}

# ---- 01. Corrected sample and supporting tables -----------------------------

core_tables <- c(
  "final_sample_table.csv",
  "sample_counts_by_cell_type_and_group.csv",
  "gene_annotation_for_counts.csv",
  "target_genes_missing_from_counts.csv"
)

invisible(copy_named(core_tables, source_table_dir, file.path(results_dir, "07_Tables"), "core_tables"))

# ---- 02. PCA plots ----------------------------------------------------------

pca_plot_stems <- c(
  "PCA_all_retained_samples",
  "PCA_HPMC_retained_samples",
  "PCA_HMEC1_retained_samples"
)

pca_files <- as.vector(outer(pca_plot_stems, c(".pdf", ".png"), paste0))
invisible(copy_named(pca_files, source_plot_dir, file.path(results_dir, "01_QC_PCA"), "QC_PCA"))

# ---- 03. Differential expression plots --------------------------------------

contrast_names <- c(
  "ShortTermPD_vs_Control",
  "LongTermPD_vs_Control",
  "LongTermPD_vs_ShortTermPD"
)
cell_types <- c("HPMC", "HMEC1")

for (cell_type in cell_types) {
  de_files <- unlist(lapply(contrast_names, function(contrast) {
    c(
      paste0("volcano_", cell_type, "_", contrast, ".pdf"),
      paste0("volcano_", cell_type, "_", contrast, ".png"),
      paste0("DEG_barplot_", cell_type, "_", contrast, ".pdf"),
      paste0("DEG_barplot_", cell_type, "_", contrast, ".png")
    )
  }))

  invisible(copy_named(
    de_files,
    source_plot_dir,
    file.path(results_dir, "02_Differential_expression", cell_type),
    paste0("differential_expression_", cell_type)
  ))
}

# ---- 04. Top-DEG heatmaps ---------------------------------------------------

for (cell_type in cell_types) {
  heatmap_files <- paste0("heatmap_top_DEGs_", cell_type, "_", contrast_names, ".pdf")
  invisible(copy_named(
    heatmap_files,
    source_plot_dir,
    file.path(results_dir, "03_Heatmaps", cell_type),
    paste0("top_DEG_heatmaps_", cell_type)
  ))
}

# ---- 05. ssGSEA outputs -----------------------------------------------------

ssgsea_files <- c(
  "ssGSEA_Hallmark_heatmap_all_retained_samples.pdf",
  "ssGSEA_Hallmark_heatmap_HPMC.pdf",
  "ssGSEA_Hallmark_heatmap_HMEC1.pdf"
)

ssgsea_tables <- c(
  "ssGSEA_Hallmark_scores_all_retained_samples.csv",
  "ssGSEA_Hallmark_scores_HPMC.csv",
  "ssGSEA_Hallmark_scores_HMEC1.csv"
)

invisible(copy_named(ssgsea_files, source_plot_dir, file.path(results_dir, "04_ssGSEA"), "ssGSEA"))
invisible(copy_named(ssgsea_tables, source_table_dir, file.path(results_dir, "04_ssGSEA"), "ssGSEA"))
invisible(copy_named(ssgsea_tables, source_table_dir, file.path(results_dir, "07_Tables", "ssGSEA"), "ssGSEA_tables"))

# ---- 06. Focused ExpandPD target outputs -----------------------------------

focused_files <- c(
  "focused_target_gene_expression.pdf",
  "focused_target_gene_expression.png"
)

focused_tables <- c(
  "focused_target_gene_normalized_counts.csv",
  "focused_target_gene_DESeq2_results.csv",
  "target_genes_missing_from_counts.csv"
)

invisible(copy_named(focused_files, source_plot_dir, file.path(results_dir, "05_Focused_ExpandPD_targets"), "focused_targets"))
invisible(copy_named(focused_tables, source_table_dir, file.path(results_dir, "05_Focused_ExpandPD_targets"), "focused_targets"))
invisible(copy_named(focused_tables, source_table_dir, file.path(results_dir, "07_Tables", "focused_targets"), "focused_target_tables"))

# ---- 07. DESeq2 and DEG count tables ----------------------------------------

deseq2_files <- unlist(lapply(cell_types, function(cell_type) {
  paste0("DESeq2_", cell_type, "_", contrast_names, ".csv")
}))

deg_count_files <- c(
  unlist(lapply(cell_types, function(cell_type) {
    paste0("DEG_counts_", cell_type, "_", contrast_names, ".csv")
  })),
  "DEG_counts_all_contrasts.csv"
)

invisible(copy_named(deseq2_files, source_table_dir, file.path(results_dir, "07_Tables", "DESeq2_results"), "DESeq2_result_tables"))
invisible(copy_named(deg_count_files, source_table_dir, file.path(results_dir, "07_Tables", "DEG_counts"), "DEG_count_tables"))

# ---- 08. Report-ready figure copies -----------------------------------------

report_ready_figures <- c(
  "PCA_all_retained_samples.pdf",
  "PCA_HPMC_retained_samples.pdf",
  "PCA_HMEC1_retained_samples.pdf",
  "volcano_HPMC_ShortTermPD_vs_Control.pdf",
  "volcano_HPMC_LongTermPD_vs_Control.pdf",
  "volcano_HPMC_LongTermPD_vs_ShortTermPD.pdf",
  "volcano_HMEC1_ShortTermPD_vs_Control.pdf",
  "volcano_HMEC1_LongTermPD_vs_Control.pdf",
  "volcano_HMEC1_LongTermPD_vs_ShortTermPD.pdf",
  "DEG_barplot_HPMC_ShortTermPD_vs_Control.pdf",
  "DEG_barplot_HPMC_LongTermPD_vs_Control.pdf",
  "DEG_barplot_HPMC_LongTermPD_vs_ShortTermPD.pdf",
  "DEG_barplot_HMEC1_ShortTermPD_vs_Control.pdf",
  "DEG_barplot_HMEC1_LongTermPD_vs_Control.pdf",
  "DEG_barplot_HMEC1_LongTermPD_vs_ShortTermPD.pdf",
  "focused_target_gene_expression.pdf",
  "ssGSEA_Hallmark_heatmap_all_retained_samples.pdf",
  "ssGSEA_Hallmark_heatmap_HPMC.pdf",
  "ssGSEA_Hallmark_heatmap_HMEC1.pdf"
)

report_ready_paths <- copy_named(
  report_ready_figures,
  source_plot_dir,
  file.path(results_dir, "06_Report_ready_figures"),
  "report_ready_figures"
)

# ---- 09. Supplementary RDS objects ------------------------------------------

supplementary_objects <- list.files(source_object_dir, pattern = "\\.rds$", full.names = FALSE)
invisible(copy_named(
  supplementary_objects,
  source_object_dir,
  file.path(results_dir, "08_Supplementary_files"),
  "supplementary_RDS_objects"
))

# ---- 10. Master Excel workbook ----------------------------------------------

read_source_table <- function(file_name) {
  read_csv(file.path(source_table_dir, file_name), show_col_types = FALSE)
}

excel_sheets <- list(
  final_sample_table = read_source_table("final_sample_table.csv"),
  sample_counts = read_source_table("sample_counts_by_cell_type_and_group.csv"),
  DEG_counts_all_contrasts = read_source_table("DEG_counts_all_contrasts.csv"),
  HPMC_ST_vs_Control = read_source_table("DESeq2_HPMC_ShortTermPD_vs_Control.csv"),
  HPMC_LT_vs_Control = read_source_table("DESeq2_HPMC_LongTermPD_vs_Control.csv"),
  HPMC_LT_vs_ST = read_source_table("DESeq2_HPMC_LongTermPD_vs_ShortTermPD.csv"),
  HMEC1_ST_vs_Control = read_source_table("DESeq2_HMEC1_ShortTermPD_vs_Control.csv"),
  HMEC1_LT_vs_Control = read_source_table("DESeq2_HMEC1_LongTermPD_vs_Control.csv"),
  HMEC1_LT_vs_ST = read_source_table("DESeq2_HMEC1_LongTermPD_vs_ShortTermPD.csv"),
  focused_target_gene_DESeq2 = read_source_table("focused_target_gene_DESeq2_results.csv"),
  focused_target_gene_counts = read_source_table("focused_target_gene_normalized_counts.csv"),
  target_genes_missing = read_source_table("target_genes_missing_from_counts.csv"),
  ssGSEA_all_samples = read_source_table("ssGSEA_Hallmark_scores_all_retained_samples.csv"),
  ssGSEA_HPMC = read_source_table("ssGSEA_Hallmark_scores_HPMC.csv"),
  ssGSEA_HMEC1 = read_source_table("ssGSEA_Hallmark_scores_HMEC1.csv")
)

excel_path <- file.path(results_dir, "07_Tables", "ExpandPD_revised_analysis_tables.xlsx")
openxlsx::write.xlsx(excel_sheets, excel_path, overwrite = TRUE)
stopifnot(file.exists(excel_path))

manifest <- bind_rows(
  manifest,
  tibble(
    file_name = basename(excel_path),
    original_path = NA_character_,
    organized_path = excel_path,
    category = "master_excel_workbook",
    file_type = file_type(excel_path)
  )
)

# ---- 11. Compact DEG summary for report -------------------------------------

deg_counts <- read_source_table("DEG_counts_all_contrasts.csv")

deg_summary <- deg_counts %>%
  filter(status %in% c("Up", "Down")) %>%
  select(cell_type, contrast, status, n) %>%
  pivot_wider(names_from = status, values_from = n, values_fill = 0) %>%
  transmute(
    cell_type,
    contrast,
    upregulated = Up,
    downregulated = Down,
    total_DEGs = Up + Down
  ) %>%
  arrange(cell_type, contrast)

expected_deg_summary <- tibble::tribble(
  ~cell_type, ~contrast, ~upregulated, ~downregulated,
  "HMEC1", "ShortTermPD_vs_Control", 170, 267,
  "HMEC1", "LongTermPD_vs_Control", 188, 199,
  "HMEC1", "LongTermPD_vs_ShortTermPD", 24, 2,
  "HPMC", "ShortTermPD_vs_Control", 453, 432,
  "HPMC", "LongTermPD_vs_Control", 365, 572,
  "HPMC", "LongTermPD_vs_ShortTermPD", 81, 110
) %>%
  mutate(total_DEGs = upregulated + downregulated) %>%
  arrange(cell_type, contrast)

stopifnot(identical(deg_summary, expected_deg_summary))

deg_summary_path <- file.path(results_dir, "07_Tables", "DEG_summary_for_report.csv")
write_csv(deg_summary, deg_summary_path)

manifest <- bind_rows(
  manifest,
  tibble(
    file_name = basename(deg_summary_path),
    original_path = NA_character_,
    organized_path = deg_summary_path,
    category = "report_DEG_summary",
    file_type = file_type(deg_summary_path)
  )
)

# ---- 12. README --------------------------------------------------------------

readme_path <- file.path(results_dir, "00_README", "README_revised_analysis.txt")

readme_lines <- c(
  "ExpandPD revised analysis results",
  "==================================",
  "",
  paste0("Run ID: ", run_id),
  "",
  "This analysis was revised after the ExpandPD meeting.",
  "D18 and D20 were excluded from all downstream analyses before PCA, DESeq2, volcano plots, DEG barplots, heatmaps, ssGSEA, and focused target-gene analyses.",
  "",
  "Excluded samples:",
  "- 07_quant, HPMC, D18, ShortTermPD",
  "- 08_quant, HPMC, D20, LongTermPD",
  "- 17_quant, HMEC1, D18_Stimulated, ShortTermPD",
  "- 18_quant, HMEC1, D20_Stimulated, LongTermPD",
  "",
  "Final sample counts:",
  "- HPMC: Control = 3, ShortTermPD = 2, LongTermPD = 3",
  "- HMEC1: Control = 3, ShortTermPD = 3, LongTermPD = 2",
  "",
  "Contrasts:",
  "- ShortTermPD vs Control",
  "- LongTermPD vs Control",
  "- LongTermPD vs ShortTermPD",
  "",
  "Main biological focus:",
  "- IL6/JAK/STAT3 signaling",
  "- TNFA/NF-kB signaling",
  "- IL17-related inflammatory response",
  "- VEGF/angiogenesis",
  "- VCAM1/ICAM1/endothelial activation",
  "- hypoxia and EMT-like remodeling",
  "",
  "Directory guide:",
  "- 01_QC_PCA: retained-sample PCA plots.",
  "- 02_Differential_expression: volcano plots and DEG barplots organized by cell type.",
  "- 03_Heatmaps: top-DEG heatmaps organized by cell type.",
  "- 04_ssGSEA: highlighted Hallmark ssGSEA heatmaps and score tables.",
  "- 05_Focused_ExpandPD_targets: focused target-gene expression plots and result tables.",
  "- 06_Report_ready_figures: selected PDF figures for manuscript/report assembly.",
  "- 07_Tables: master workbook, compact DEG summary, and organized CSV tables.",
  "- 08_Supplementary_files: revised RDS objects copied from the successful analysis run."
)

writeLines(readme_lines, readme_path)
stopifnot(file.exists(readme_path))

manifest <- bind_rows(
  manifest,
  tibble(
    file_name = basename(readme_path),
    original_path = NA_character_,
    organized_path = readme_path,
    category = "README",
    file_type = file_type(readme_path)
  )
)

# ---- 13. Manifest and final validation --------------------------------------

manifest_path <- file.path(results_dir, "manifest_generated_files.csv")
write_csv(manifest, manifest_path)

manifest <- bind_rows(
  manifest,
  tibble(
    file_name = basename(manifest_path),
    original_path = NA_character_,
    organized_path = manifest_path,
    category = "manifest",
    file_type = file_type(manifest_path)
  )
)

write_csv(manifest, manifest_path)

required_final_files <- c(
  file.path(results_dir, "07_Tables", core_tables),
  file.path(results_dir, "01_QC_PCA", pca_files),
  file.path(results_dir, "04_ssGSEA", c(ssgsea_files, ssgsea_tables)),
  file.path(results_dir, "05_Focused_ExpandPD_targets", c(focused_files, focused_tables)),
  file.path(results_dir, "06_Report_ready_figures", report_ready_figures),
  excel_path,
  deg_summary_path,
  readme_path,
  manifest_path
)

missing_final_files <- required_final_files[!file.exists(required_final_files)]
if (length(missing_final_files) > 0) {
  stop("Missing required final files:\n", paste(missing_final_files, collapse = "\n"), call. = FALSE)
}

cat("\nORGANIZATION COMPLETE\n")
cat("Files copied: ", nrow(manifest) - 4L, "\n", sep = "")
cat("Report-ready figures: ", length(report_ready_paths), "\n", sep = "")
cat("Excel workbook: ", excel_path, "\n", sep = "")
cat("README: ", readme_path, "\n", sep = "")
cat("Organized results folder: ", results_dir, "\n", sep = "")
