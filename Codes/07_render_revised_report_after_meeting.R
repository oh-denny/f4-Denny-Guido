# Render the revised ExpandPD report after meeting feedback.
# This script is used because pandoc/quarto/libreoffice are not available in
# the current execution environment. It generates DOCX with officer and PDF
# directly with R graphics, while the RMarkdown source is saved separately.

suppressPackageStartupMessages({
  library(officer)
  library(flextable)
  library(magick)
  library(DESeq2)
  library(ComplexHeatmap)
  library(circlize)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(grid)
  library(png)
})

run_id <- "20260616_183833"
results_dir <- file.path("Results", "revised_analysis", run_id)
report_dir <- file.path(results_dir, "09_Report")
asset_dir <- file.path(report_dir, "assets")

dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(asset_dir, recursive = TRUE, showWarnings = FALSE)

docx_path <- file.path(report_dir, paste0("ExpandPD_revised_report_after_meeting_", run_id, ".docx"))
pdf_path <- file.path(report_dir, paste0("ExpandPD_revised_report_after_meeting_", run_id, ".pdf"))
rmd_code_path <- file.path("Codes", "06_generate_revised_report_after_meeting.Rmd")
rmd_report_path <- file.path(report_dir, "06_generate_revised_report_after_meeting.Rmd")

table_dir <- file.path(results_dir, "07_Tables")
plot_dir <- file.path("Plots", "revised_analysis", run_id)
object_dir <- file.path("Objects", "revised_analysis", run_id)

required_inputs <- c(
  file.path(table_dir, "final_sample_table.csv"),
  file.path(table_dir, "sample_counts_by_cell_type_and_group.csv"),
  file.path(table_dir, "DEG_summary_for_report.csv"),
  file.path(table_dir, "ExpandPD_revised_analysis_tables.xlsx"),
  file.path(table_dir, "focused_targets", "focused_target_gene_DESeq2_results.csv"),
  file.path(table_dir, "focused_targets", "target_genes_missing_from_counts.csv"),
  file.path(plot_dir, "focused_target_gene_heatmap_zscore.png"),
  file.path(object_dir, "dds_hpmc_revised.rds"),
  file.path(object_dir, "dds_hmec1_revised.rds")
)

missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0) {
  stop("Missing required inputs:\n", paste(missing_inputs, collapse = "\n"), call. = FALSE)
}

figures_inserted <- 0L
tables_inserted <- 0L
missing_paths <- character()

read_tbl <- function(path) {
  read_csv(path, show_col_types = FALSE)
}

copy_asset <- function(path, name = basename(path)) {
  if (!file.exists(path)) {
    missing_paths <<- c(missing_paths, path)
    return(NA_character_)
  }
  out <- file.path(asset_dir, name)
  file.copy(path, out, overwrite = TRUE, copy.mode = FALSE, copy.date = FALSE)
  out
}

combine_images <- function(paths, out_name, ncol = 3) {
  stopifnot(all(file.exists(paths)))
  imgs <- image_read(paths)
  imgs <- image_resize(imgs, "1600x1200")
  rows <- split(seq_along(imgs), ceiling(seq_along(imgs) / ncol))
  row_imgs <- lapply(rows, function(idx) image_append(imgs[idx], stack = FALSE))
  combined <- image_append(image_join(row_imgs), stack = TRUE)
  out <- file.path(asset_dir, out_name)
  image_write(combined, out)
  out
}

save_complex_heatmap_png <- function(ht, path, width = 3000, height = 2300, res = 300) {
  png(path, width = width, height = height, res = res)
  draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
  dev.off()
  path
}

group_cols <- c("Control" = "#207245", "ShortTermPD" = "#3156A3", "LongTermPD" = "#A33A3A")
cell_cols <- c("HPMC" = "#6A4C93", "HMEC1" = "#E07A32")

# ---- Tables -----------------------------------------------------------------

final_sample_table <- read_tbl(file.path(table_dir, "final_sample_table.csv"))
sample_counts <- read_tbl(file.path(table_dir, "sample_counts_by_cell_type_and_group.csv"))
deg_summary <- read_tbl(file.path(table_dir, "DEG_summary_for_report.csv"))
target_missing <- read_tbl(file.path(table_dir, "focused_targets", "target_genes_missing_from_counts.csv"))

# ---- Report assets ----------------------------------------------------------

pca_all <- copy_asset(file.path(results_dir, "01_QC_PCA", "PCA_all_retained_samples.png"))
pca_hpmc <- copy_asset(file.path(results_dir, "01_QC_PCA", "PCA_HPMC_retained_samples.png"))
pca_hmec1 <- copy_asset(file.path(results_dir, "01_QC_PCA", "PCA_HMEC1_retained_samples.png"))
focused_heatmap <- copy_asset(file.path(plot_dir, "focused_target_gene_heatmap_zscore.png"))

hpmc_barplots <- combine_images(
  file.path(plot_dir, paste0(
    "DEG_barplot_HPMC_",
    c("ShortTermPD_vs_Control", "LongTermPD_vs_Control", "LongTermPD_vs_ShortTermPD"),
    ".png"
  )),
  "Figure_2_HPMC_DEG_barplots.png"
)

hmec1_barplots <- combine_images(
  file.path(plot_dir, paste0(
    "DEG_barplot_HMEC1_",
    c("ShortTermPD_vs_Control", "LongTermPD_vs_Control", "LongTermPD_vs_ShortTermPD"),
    ".png"
  )),
  "Figure_3_HMEC1_DEG_barplots.png"
)

hpmc_volcano <- combine_images(
  file.path(plot_dir, paste0(
    "volcano_HPMC_",
    c("ShortTermPD_vs_Control", "LongTermPD_vs_Control", "LongTermPD_vs_ShortTermPD"),
    ".png"
  )),
  "Figure_4_HPMC_volcano_plots.png"
)

hmec1_volcano <- combine_images(
  file.path(plot_dir, paste0(
    "volcano_HMEC1_",
    c("ShortTermPD_vs_Control", "LongTermPD_vs_Control", "LongTermPD_vs_ShortTermPD"),
    ".png"
  )),
  "Figure_5_HMEC1_volcano_plots.png"
)

# Regenerate top-DEG heatmaps as PNG assets because source heatmaps are PDF-only.
make_top_deg_heatmap <- function(dds, result_csv, cell_type, contrast_label) {
  res_tbl <- read_tbl(result_csv)
  selected <- res_tbl %>%
    filter(status != "NS", !is.na(padj)) %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    slice_head(n = 50)
  if (nrow(selected) < 2) {
    selected <- res_tbl %>%
      filter(!is.na(pvalue)) %>%
      arrange(pvalue, desc(abs(log2FoldChange))) %>%
      slice_head(n = 50)
  }

  ids <- intersect(selected$gene_id, rownames(dds))
  vsd <- vst(dds, blind = TRUE)
  mat <- assay(vsd)[ids, , drop = FALSE]
  mat_z <- t(scale(t(mat)))
  mat_z[is.na(mat_z)] <- 0

  labels <- selected$gene_symbol[match(rownames(mat_z), selected$gene_id)]
  labels[is.na(labels) | labels == ""] <- rownames(mat_z)[is.na(labels) | labels == ""]
  rownames(mat_z) <- make.unique(labels)

  meta <- as.data.frame(colData(dds)) %>%
    rownames_to_column("sample_id") %>%
    mutate(group2 = factor(group2, levels = c("Control", "ShortTermPD", "LongTermPD"))) %>%
    arrange(group2)
  mat_z <- mat_z[, meta$sample_id, drop = FALSE]

  ht <- Heatmap(
    mat_z,
    name = "VST\nz-score",
    col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
    top_annotation = HeatmapAnnotation(Group = meta$group2, col = list(Group = group_cols)),
    column_split = meta$group2,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 7),
    column_names_gp = gpar(fontsize = 8),
    column_title = paste(cell_type, contrast_label)
  )

  out <- file.path(asset_dir, paste0("top_DEG_heatmap_", cell_type, "_", contrast_label, ".png"))
  save_complex_heatmap_png(ht, out, width = 2600, height = 2600)
}

dds_hpmc <- readRDS(file.path(object_dir, "dds_hpmc_revised.rds"))
dds_hmec1 <- readRDS(file.path(object_dir, "dds_hmec1_revised.rds"))

heatmap_assets <- c(
  make_top_deg_heatmap(dds_hpmc, file.path(table_dir, "DESeq2_results", "DESeq2_HPMC_ShortTermPD_vs_Control.csv"), "HPMC", "ShortTermPD_vs_Control"),
  make_top_deg_heatmap(dds_hpmc, file.path(table_dir, "DESeq2_results", "DESeq2_HPMC_LongTermPD_vs_Control.csv"), "HPMC", "LongTermPD_vs_Control"),
  make_top_deg_heatmap(dds_hpmc, file.path(table_dir, "DESeq2_results", "DESeq2_HPMC_LongTermPD_vs_ShortTermPD.csv"), "HPMC", "LongTermPD_vs_ShortTermPD"),
  make_top_deg_heatmap(dds_hmec1, file.path(table_dir, "DESeq2_results", "DESeq2_HMEC1_ShortTermPD_vs_Control.csv"), "HMEC1", "ShortTermPD_vs_Control"),
  make_top_deg_heatmap(dds_hmec1, file.path(table_dir, "DESeq2_results", "DESeq2_HMEC1_LongTermPD_vs_Control.csv"), "HMEC1", "LongTermPD_vs_Control"),
  make_top_deg_heatmap(dds_hmec1, file.path(table_dir, "DESeq2_results", "DESeq2_HMEC1_LongTermPD_vs_ShortTermPD.csv"), "HMEC1", "LongTermPD_vs_ShortTermPD")
)

# Regenerate ssGSEA heatmaps as PNG assets from score tables.
make_ssgsea_heatmap <- function(score_csv, label, split_by_cell = FALSE) {
  score_tbl <- read_tbl(score_csv) %>%
    mutate(
      group1 = factor(group1, levels = c("HPMC", "HMEC1")),
      group2 = factor(group2, levels = c("Control", "ShortTermPD", "LongTermPD"))
    )
  meta <- score_tbl %>%
    distinct(sample, group1, group2) %>%
    arrange(group1, group2)
  mat <- score_tbl %>%
    select(hallmark, sample, ssgsea_score) %>%
    pivot_wider(names_from = sample, values_from = ssgsea_score) %>%
    column_to_rownames("hallmark") %>%
    as.matrix()
  mat <- mat[, meta$sample, drop = FALSE]
  mat_z <- t(scale(t(mat)))
  mat_z[is.na(mat_z)] <- 0

  if (split_by_cell) {
    top_annot <- HeatmapAnnotation(
      Cell_type = meta$group1,
      Group = meta$group2,
      col = list(Cell_type = cell_cols, Group = group_cols)
    )
    split_value <- interaction(meta$group1, meta$group2, drop = TRUE, sep = " | ")
  } else {
    top_annot <- HeatmapAnnotation(Group = meta$group2, col = list(Group = group_cols))
    split_value <- meta$group2
  }

  ht <- Heatmap(
    mat_z,
    name = "ssGSEA\nz-score",
    col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
    top_annotation = top_annot,
    column_split = split_value,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_column_names = TRUE,
    row_names_gp = gpar(fontsize = 8),
    column_names_gp = gpar(fontsize = 7),
    column_title = paste("Highlighted Hallmark pathways:", label)
  )

  out <- file.path(asset_dir, paste0("ssGSEA_", label, ".png"))
  save_complex_heatmap_png(ht, out, width = 3000, height = 1900)
}

ssgsea_assets <- c(
  make_ssgsea_heatmap(file.path(results_dir, "04_ssGSEA", "ssGSEA_Hallmark_scores_all_retained_samples.csv"), "all_retained_samples", TRUE),
  make_ssgsea_heatmap(file.path(results_dir, "04_ssGSEA", "ssGSEA_Hallmark_scores_HPMC.csv"), "HPMC", FALSE),
  make_ssgsea_heatmap(file.path(results_dir, "04_ssGSEA", "ssGSEA_Hallmark_scores_HMEC1.csv"), "HMEC1", FALSE)
)

all_figure_assets <- c(
  pca_all, pca_hpmc, pca_hmec1, hpmc_barplots, hmec1_barplots,
  hpmc_volcano, hmec1_volcano, heatmap_assets, focused_heatmap,
  ssgsea_assets
)
stopifnot(all(file.exists(all_figure_assets)))

# ---- RMarkdown source -------------------------------------------------------

rmd_text <- c(
  "---",
  "title: \"ExpandPD RNA-seq Revised Analysis Report\"",
  "subtitle: \"Update after sample QC correction and meeting feedback\"",
  "output:",
  "  word_document: default",
  "  pdf_document: default",
  "---",
  "",
  "This RMarkdown file is the report source for the revised ExpandPD RNA-seq update.",
  "In this environment, pandoc/quarto/libreoffice were unavailable, so the companion",
  "`Codes/07_render_revised_report_after_meeting.R` script generated the DOCX using",
  "`officer` and the PDF directly with R graphics. The text, tables, and figure paths",
  "mirror the rendered report outputs in `Results/revised_analysis/20260616_183833/09_Report/`.",
  "",
  "## Executive summary",
  "",
  "This report updates the previous ExpandPD RNA-seq analysis after requested corrections",
  "from the meeting/email. Main updates included exclusion of D18 and D20, confirmation",
  "of sample annotation including sample 17, rebuilding DESeq2 objects after filtering,",
  "independent HPMC and HMEC1 re-analysis, addition of LongTermPD vs ShortTermPD, and",
  "focused evaluation of inflammatory, angiogenic, adhesion, STAT3/AP-1, and remodeling signatures.",
  "",
  "## Reproducibility",
  "",
  "The rendered report was generated by `Codes/07_render_revised_report_after_meeting.R`.",
  "Source figures and tables were read from `Results/revised_analysis/20260616_183833/`."
)
if (!file.exists(rmd_code_path)) {
  writeLines(rmd_text, rmd_code_path)
}
invisible(file.copy(rmd_code_path, rmd_report_path, overwrite = TRUE))

# ---- DOCX helpers -----------------------------------------------------------

make_ft <- function(x) {
  ft <- flextable(x)
  ft <- flextable::autofit(ft)
  ft <- flextable::fontsize(ft, size = 8, part = "all")
  ft <- flextable::bold(ft, part = "header")
  ft
}

add_heading <- function(doc, text, level = 1) {
  body_add_par(doc, text, style = paste0("heading ", level))
}

add_pars <- function(doc, paragraphs) {
  for (p in paragraphs) {
    doc <- body_add_par(doc, p, style = "Normal")
  }
  doc
}

add_table_docx <- function(doc, x, caption) {
  tables_inserted <<- tables_inserted + 1L
  doc <- body_add_par(doc, caption, style = "Normal")
  body_add_flextable(doc, make_ft(x))
}

add_figure_docx <- function(doc, path, caption, width = 6.6, height = 4.6) {
  figures_inserted <<- figures_inserted + 1L
  doc <- body_add_img(doc, src = path, width = width, height = height)
  body_add_par(doc, caption, style = "Normal")
}

# ---- DOCX report ------------------------------------------------------------

doc <- read_docx()
doc <- body_add_par(doc, "ExpandPD RNA-seq Revised Analysis Report", style = "heading 1")
doc <- body_add_par(doc, "Update after sample QC correction and meeting feedback", style = "centered")
doc <- body_add_par(doc, paste0("Run ID: ", run_id), style = "Normal")

doc <- add_heading(doc, "1. Executive summary", 1)
doc <- add_pars(doc, c(
  "This report updates the previous ExpandPD RNA-seq analysis after the requested corrections from the meeting/email.",
  "The main updates were exclusion of D18 and D20 due to low RNA amount/outlier behavior; confirmation and correction of sample annotation, including sample 17; rebuilding of DESeq2 objects after filtering; re-analysis of HPMC and HMEC1 independently; addition of the LongTermPD vs ShortTermPD contrast; and focused evaluation of pathways and target genes related to IL-6, IL-17, VEGF/angiogenesis, NF-kB, STAT3/AP-1, VCAM1/ICAM1 and inflammatory remodeling."
))

doc <- add_heading(doc, "2. Requested corrections and how they were addressed", 1)
corrections <- tibble::tribble(
  ~`Requested correction`, ~`Action performed`, ~`Output generated`,
  "Remove samples 7 and 8 / D18 and D20 because of QC concerns", "Removed D18 and D20 from both HPMC and HMEC1 downstream analyses: 07_quant HPMC D18 ShortTermPD; 08_quant HPMC D20 LongTermPD; 17_quant HMEC1 D18_Stimulated ShortTermPD; 18_quant HMEC1 D20_Stimulated LongTermPD.", "Revised sample table, rebuilt DESeq2 objects, updated PCA, DEGs, heatmaps and ssGSEA.",
  "Confirm sample 17 annotation", "Confirmed that 17_quant was annotated as ShortTermPD before filtering. It was then removed because it corresponds to D18_Stimulated.", "Final sample table and README.",
  "Show PCA separation between HPMC and HMEC1", "Generated PCA with all retained samples, colored by cell type and shaped by group.", "PCA_all_retained_samples.",
  "Evaluate ShortTermPD vs LongTermPD effects", "Added LongTermPD vs ShortTermPD contrast for HPMC and HMEC1.", "DESeq2 tables, volcano plots, DEG barplots and top-DEG heatmaps.",
  "Focus on pathways/genes relevant to the manuscript", "Generated selected Hallmark ssGSEA heatmaps and a focused target-gene z-score heatmap.", "ssGSEA heatmaps and focused target-gene heatmap."
)
doc <- add_table_docx(doc, corrections, "Table 1. Requested corrections and analysis actions.")

doc <- add_heading(doc, "3. Updated sample structure", 1)
doc <- add_pars(doc, c(
  "After removal of D18 and D20, 16 samples were retained.",
  "HPMC retained samples: Control = 3, ShortTermPD = 2, LongTermPD = 3. HMEC1 retained samples: Control = 3, ShortTermPD = 3, LongTermPD = 2. Overall totals were Control = 6, ShortTermPD = 5, LongTermPD = 5."
))
doc <- add_table_docx(doc, final_sample_table, "Table 2. Final retained sample table.")
doc <- add_table_docx(doc, sample_counts, "Table 3. Retained sample counts by cell type and group.")

doc <- add_heading(doc, "4. Updated methodology", 1)
doc <- add_pars(doc, c(
  "The revised analysis reused the previous RNA-seq workflow structure and updated it after sample QC correction. Salmon quantification files were imported with tximport and summarized at gene level.",
  "D18 and D20 samples were filtered before all downstream analyses. DESeq2 was then used for normalization and differential expression. Variance-stabilizing transformation was used for PCA and heatmap visualization.",
  "Separate DESeq2 models were fitted for HPMC and HMEC1. For each cell type, the contrasts were ShortTermPD vs Control, LongTermPD vs Control, and LongTermPD vs ShortTermPD.",
  "Pathway-level analyses used ssGSEA with selected Hallmark gene sets, and focused gene-level analyses evaluated ExpandPD-relevant inflammatory, angiogenic, adhesion, and remodeling targets."
))

doc <- add_heading(doc, "5. PCA and quality control", 1)
doc <- add_figure_docx(doc, pca_all, "Figure 1A. PCA of all retained samples, colored by cell type and shaped by experimental group.", 6.5, 4.8)
doc <- add_figure_docx(doc, pca_hpmc, "Figure 1B. PCA of retained HPMC samples.", 6.2, 4.8)
doc <- add_figure_docx(doc, pca_hmec1, "Figure 1C. PCA of retained HMEC1 samples.", 6.2, 4.8)
doc <- add_pars(doc, c(
  "The combined PCA confirms clear transcriptomic separation between HPMC and HMEC1, supporting independent downstream analysis for each cell type.",
  "After removing D18 and D20, PCA interpretation is based on retained samples only. HPMC and HMEC1 show cell-type-specific response patterns to ShortTermPD and LongTermPD conditions."
))

doc <- add_heading(doc, "6. Differential expression analysis", 1)
doc <- add_table_docx(doc, deg_summary, "Table 4. Compact DEG summary for report.")
doc <- add_pars(doc, c(
  "HMEC1: ShortTermPD vs Control showed 170 upregulated and 267 downregulated genes; LongTermPD vs Control showed 188 upregulated and 199 downregulated genes; LongTermPD vs ShortTermPD showed 24 upregulated and 2 downregulated genes.",
  "HPMC: ShortTermPD vs Control showed 453 upregulated and 432 downregulated genes; LongTermPD vs Control showed 365 upregulated and 572 downregulated genes; LongTermPD vs ShortTermPD showed 81 upregulated and 110 downregulated genes."
))
doc <- add_figure_docx(doc, hpmc_barplots, "Figure 2. DEG summary barplots for HPMC contrasts.", 6.8, 2.7)
doc <- add_figure_docx(doc, hmec1_barplots, "Figure 3. DEG summary barplots for HMEC1 contrasts.", 6.8, 2.7)
doc <- add_figure_docx(doc, hpmc_volcano, "Figure 4. Volcano plots for HPMC contrasts.", 6.8, 2.8)
doc <- add_figure_docx(doc, hmec1_volcano, "Figure 5. Volcano plots for HMEC1 contrasts.", 6.8, 2.8)

doc <- add_heading(doc, "7. Heatmaps of top differentially expressed genes", 1)
for (i in seq_along(heatmap_assets)) {
  doc <- add_figure_docx(doc, heatmap_assets[i], paste0("Figure 6.", i, ". Top differentially expressed genes heatmap."), 5.8, 5.2)
}
doc <- add_pars(doc, c(
  "HPMC shows a stronger transcriptional response than HMEC1 based on the number of DEGs.",
  "The LongTermPD vs ShortTermPD contrast reveals condition-specific differences, especially in HPMC. These patterns support distinct effects of PDE composition on mesothelial and endothelial-related cell responses."
))

doc <- add_heading(doc, "8. Focused ExpandPD target-gene analysis", 1)
doc <- add_figure_docx(doc, focused_heatmap, "Figure 7. Focused ExpandPD target-gene heatmap using gene-wise z-score values from log2(normalized count + 1).", 6.8, 4.8)
doc <- add_pars(doc, c(
  "The focused heatmap summarizes IL6, CXCL8, IL17RA, IL17RC, VEGFA, VCAM1, ICAM1, STAT3, FOS, NFKB1, NFKBIA, CCL2, CXCL1, CXCL2, TGFB1, MMP2 and MMP9 across all retained samples. IL17A was not detected in the count matrix for this focused heatmap.",
  "JUN and SERPINE1 were not available in the count matrix and were therefore not included, as recorded in target_genes_missing_from_counts.csv.",
  "These genes connect the RNA-seq signal to IL-6/JAK/STAT3 signaling, IL-17-related mesothelial inflammatory responses, VEGF/angiogenesis, NF-kB/AP-1-associated inflammatory regulation, and adhesion/endothelial activation markers such as VCAM1 and ICAM1."
))

doc <- add_heading(doc, "9. ssGSEA pathway analysis", 1)
doc <- add_figure_docx(doc, ssgsea_assets[1], "Figure 8A. ssGSEA heatmap for all retained samples.", 6.8, 4.2)
doc <- add_figure_docx(doc, ssgsea_assets[2], "Figure 8B. ssGSEA heatmap for HPMC.", 6.8, 4.2)
doc <- add_figure_docx(doc, ssgsea_assets[3], "Figure 8C. ssGSEA heatmap for HMEC1.", 6.8, 4.2)
doc <- add_pars(doc, c(
  "The selected Hallmark pathways emphasize IL6/JAK/STAT3 signaling, TNFA signaling via NF-kB, inflammatory response, angiogenesis, hypoxia, epithelial mesenchymal transition, complement, interferon gamma response and interferon alpha response.",
  "The pathway-level results suggest cell-type-specific inflammatory and angiogenic transcriptional programs after exposure to ShortTermPD and LongTermPD conditions."
))

doc <- add_heading(doc, "10. Biological interpretation in relation to the manuscript", 1)
doc <- add_pars(doc, c(
  "The revised RNA-seq analysis supports the idea that ShortTermPD and LongTermPD conditions induce distinct transcriptional and pathway-level responses in HPMC and HMEC1.",
  "These effects are especially relevant for inflammatory and angiogenic pathways, including IL-6/JAK/STAT3, TNFA/NF-kB, IL-17-related inflammation, VEGF/angiogenesis and adhesion-associated remodeling.",
  "The results are consistent with the manuscript focus and may indicate that PDE composition contributes to cell-type-specific inflammatory and remodeling signatures. These data should be interpreted as transcriptomic support rather than direct proof of mechanism."
))

doc <- add_heading(doc, "11. Limitations", 1)
doc <- add_pars(doc, c(
  "After QC exclusion, some groups have n = 2, which limits statistical power.",
  "The analysis is based on bulk RNA-seq profiles of in vitro cell responses and should be interpreted together with qPCR, ELISA and cell assay results.",
  "JUN and SERPINE1 were missing from the count matrix and could not be evaluated in the focused target-gene heatmap. IL17A was also not detected among plotted focused genes.",
  "Results should be interpreted as pathway-level and transcriptomic signatures, not direct mechanistic proof."
))

doc <- add_heading(doc, "12. Conclusion", 1)
doc <- add_pars(doc, c(
  "The requested corrections were implemented, and D18 and D20 were removed from all downstream analyses.",
  "HPMC and HMEC1 were clearly separated at the transcriptomic level and display distinct responses to ShortTermPD and LongTermPD conditions.",
  "The added LongTermPD vs ShortTermPD contrast directly addresses the requested comparison.",
  "Focused pathway analysis highlights inflammatory and angiogenesis-associated signatures relevant to the ExpandPD manuscript."
))

doc <- add_heading(doc, "13. Appendix / Supplementary tables", 1)
doc <- add_pars(doc, c(
  paste0("Full tables are available in: ", file.path(table_dir, "ExpandPD_revised_analysis_tables.xlsx")),
  "Important supplementary files include final_sample_table.csv, DEG_summary_for_report.csv, focused_target_gene_DESeq2_results.csv, focused_target_gene_heatmap_zscore_matrix.csv, ssGSEA_Hallmark_scores_all_retained_samples.csv, ssGSEA_Hallmark_scores_HPMC.csv and ssGSEA_Hallmark_scores_HMEC1.csv."
))

print(doc, target = docx_path)

# ---- PDF report -------------------------------------------------------------

pdf_figures_inserted <- 0L
pdf_tables_inserted <- 0L

wrap <- function(x, width = 95) paste(strwrap(x, width = width), collapse = "\n")

draw_text_page <- function(title, paragraphs, size_title = 18, size_body = 10) {
  grid.newpage()
  grid.text(title, x = 0.06, y = 0.94, just = c("left", "top"),
            gp = gpar(fontsize = size_title, fontface = "bold"))
  y <- 0.86
  for (p in paragraphs) {
    grid.text(wrap(p), x = 0.06, y = y, just = c("left", "top"),
              gp = gpar(fontsize = size_body, lineheight = 1.12))
    y <- y - (0.045 * (length(strwrap(p, width = 95)) + 1))
    if (y < 0.08) break
  }
}

draw_table_page <- function(title, x) {
  pdf_tables_inserted <<- pdf_tables_inserted + 1L
  grid.newpage()
  grid.text(title, x = 0.06, y = 0.95, just = c("left", "top"),
            gp = gpar(fontsize = 15, fontface = "bold"))
  shown <- head(x, 22)
  tg <- gridExtra::tableGrob(shown, rows = NULL, theme = gridExtra::ttheme_minimal(base_size = 7))
  grid.draw(editGrob(tg, vp = viewport(x = 0.5, y = 0.48, width = 0.9, height = 0.78)))
}

draw_image_page <- function(title, path, caption) {
  pdf_figures_inserted <<- pdf_figures_inserted + 1L
  grid.newpage()
  grid.text(title, x = 0.06, y = 0.95, just = c("left", "top"),
            gp = gpar(fontsize = 15, fontface = "bold"))
  img <- png::readPNG(path)
  grid.raster(img, x = 0.5, y = 0.53, width = 0.88, height = 0.72, interpolate = TRUE)
  grid.text(wrap(caption, width = 105), x = 0.06, y = 0.12, just = c("left", "top"),
            gp = gpar(fontsize = 8.5))
}

pdf(pdf_path, width = 8.27, height = 11.69, onefile = TRUE)
draw_text_page(
  "ExpandPD RNA-seq Revised Analysis Report",
  c(
    "Update after sample QC correction and meeting feedback.",
    paste0("Run ID: ", run_id),
    "This report updates the previous ExpandPD RNA-seq analysis after requested corrections from the meeting/email. The main updates were D18/D20 exclusion, sample annotation confirmation including sample 17, DESeq2 rebuilding after filtering, independent HPMC and HMEC1 analysis, LongTermPD vs ShortTermPD contrast, and focused inflammatory/angiogenic pathway evaluation."
  ),
  size_title = 20
)
draw_table_page("Requested corrections and actions", corrections)
draw_text_page("Updated sample structure and methodology", c(
  "After removal of D18 and D20, 16 samples were retained: HPMC Control = 3, ShortTermPD = 2, LongTermPD = 3; HMEC1 Control = 3, ShortTermPD = 3, LongTermPD = 2.",
  "Salmon quantification files were imported with tximport and summarized at gene level. D18 and D20 were filtered before all downstream analyses. DESeq2 was used for normalization and differential expression, variance-stabilizing transformation was used for PCA/heatmaps, and ssGSEA used selected Hallmark gene sets.",
  "Contrasts were ShortTermPD vs Control, LongTermPD vs Control and LongTermPD vs ShortTermPD."
))
draw_table_page("Final retained sample table", final_sample_table)
draw_table_page("DEG summary", deg_summary)
draw_image_page("Figure 1A. PCA all retained samples", pca_all, "Combined PCA confirms clear transcriptomic separation between HPMC and HMEC1.")
draw_image_page("Figure 1B. PCA HPMC", pca_hpmc, "PCA of retained HPMC samples.")
draw_image_page("Figure 1C. PCA HMEC1", pca_hmec1, "PCA of retained HMEC1 samples.")
draw_image_page("Figure 2. HPMC DEG barplots", hpmc_barplots, "DEG summary barplots for HPMC contrasts.")
draw_image_page("Figure 3. HMEC1 DEG barplots", hmec1_barplots, "DEG summary barplots for HMEC1 contrasts.")
draw_image_page("Figure 4. HPMC volcano plots", hpmc_volcano, "Volcano plots for HPMC contrasts.")
draw_image_page("Figure 5. HMEC1 volcano plots", hmec1_volcano, "Volcano plots for HMEC1 contrasts.")
for (i in seq_along(heatmap_assets)) {
  draw_image_page(paste0("Figure 6.", i, ". Top-DEG heatmap"), heatmap_assets[i], "Top differentially expressed gene heatmap for the indicated cell type and contrast.")
}
draw_text_page("Top-DEG heatmap interpretation", c(
  "HPMC shows a stronger transcriptional response than HMEC1 based on the number of DEGs.",
  "The LongTermPD vs ShortTermPD contrast reveals condition-specific differences especially in HPMC. These patterns support distinct effects of PDE composition on mesothelial and endothelial-related cell responses."
))
draw_image_page("Figure 7. Focused ExpandPD target genes", focused_heatmap, "Focused target-gene z-score heatmap using log2(normalized count + 1) values. JUN and SERPINE1 were not available in the count matrix and were not included.")
draw_image_page("Figure 8A. ssGSEA all retained samples", ssgsea_assets[1], "Selected Hallmark ssGSEA heatmap for all retained samples.")
draw_image_page("Figure 8B. ssGSEA HPMC", ssgsea_assets[2], "Selected Hallmark ssGSEA heatmap for HPMC.")
draw_image_page("Figure 8C. ssGSEA HMEC1", ssgsea_assets[3], "Selected Hallmark ssGSEA heatmap for HMEC1.")
draw_text_page("Biological interpretation, limitations and conclusion", c(
  "The revised RNA-seq analysis supports the idea that ShortTermPD and LongTermPD conditions induce distinct transcriptional and pathway-level responses in HPMC and HMEC1. These effects are especially relevant for IL-6/JAK/STAT3, TNFA/NF-kB, IL-17-related inflammation, VEGF/angiogenesis and adhesion-associated remodeling.",
  "After QC exclusion, some groups have n = 2, limiting statistical power. Results are based on bulk RNA-seq profiles of in vitro cell responses and should be interpreted together with qPCR, ELISA and cell assay results. JUN and SERPINE1 were missing from the count matrix, and results should be interpreted as pathway-level transcriptomic signatures rather than direct mechanistic proof.",
  "The requested corrections were implemented. D18 and D20 were removed from downstream analyses, HPMC and HMEC1 remained clearly separated, the LongTermPD vs ShortTermPD contrast was added, and focused pathway analysis highlights inflammatory and angiogenesis-associated signatures relevant to the ExpandPD manuscript.",
  paste0("Full supplementary tables are available in: ", file.path(table_dir, "ExpandPD_revised_analysis_tables.xlsx"))
))
dev.off()

stopifnot(file.exists(docx_path), file.exists(pdf_path), file.exists(rmd_code_path), file.exists(rmd_report_path))

cat("\nREPORT GENERATION COMPLETE\n")
cat("DOCX report: ", docx_path, "\n", sep = "")
cat("PDF report: ", pdf_path, "\n", sep = "")
cat("Figures inserted: ", figures_inserted, "\n", sep = "")
cat("Tables inserted: ", tables_inserted, "\n", sep = "")
cat("PDF figures inserted: ", pdf_figures_inserted, "\n", sep = "")
cat("PDF tables inserted: ", pdf_tables_inserted, "\n", sep = "")
cat("Missing figure/table paths: ", ifelse(length(missing_paths) == 0, "none", paste(missing_paths, collapse = "; ")), "\n", sep = "")
