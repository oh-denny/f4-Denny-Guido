# Build a cleaner formatted revised ExpandPD report from existing results only.
# RNA-seq analysis is not rerun.

suppressPackageStartupMessages({
  library(officer)
  library(flextable)
  library(magick)
  library(readr)
  library(dplyr)
  library(tibble)
  library(grid)
  library(png)
})

run_id <- "20260616_183833"
results_dir <- file.path("Results", "revised_analysis", run_id)
source_report_asset_dir <- file.path(results_dir, "09_Report", "assets")
formatted_dir <- file.path(results_dir, "09_Report_formatted")
asset_dir <- file.path(formatted_dir, "assets")
table_dir <- file.path(results_dir, "07_Tables")
plot_dir <- file.path("Plots", "revised_analysis", run_id)

dir.create(formatted_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(asset_dir, recursive = TRUE, showWarnings = FALSE)

docx_path <- file.path(formatted_dir, "ExpandPD_revised_report_after_meeting_FORMATTED.docx")
pdf_path <- file.path(formatted_dir, "ExpandPD_revised_report_after_meeting_FORMATTED.pdf")
rmd_code_path <- file.path("Codes", "06_generate_revised_report_after_meeting.Rmd")
rmd_formatted_path <- file.path(formatted_dir, "ExpandPD_revised_report_after_meeting_FORMATTED.Rmd")

missing_files <- character()
main_figures <- 4L
supplementary_figures <- 0L

copy_asset <- function(source, target_name = basename(source)) {
  if (!file.exists(source)) {
    missing_files <<- c(missing_files, source)
    return(NA_character_)
  }
  target <- file.path(asset_dir, target_name)
  file.copy(source, target, overwrite = TRUE, copy.mode = FALSE, copy.date = FALSE)
  target
}

need <- function(path) {
  if (!file.exists(path)) missing_files <<- c(missing_files, path)
  path
}

final_sample_table <- read_csv(need(file.path(table_dir, "final_sample_table.csv")), show_col_types = FALSE)
deg_summary_raw <- read_csv(need(file.path(table_dir, "DEG_summary_for_report.csv")), show_col_types = FALSE)

sample_compact <- tibble::tribble(
  ~`Cell type`, ~Control, ~ShortTermPD, ~LongTermPD, ~Total,
  "HPMC", 3, 2, 3, 8,
  "HMEC1", 3, 3, 2, 8,
  "Total", 6, 5, 5, 16
)

deg_summary <- deg_summary_raw %>%
  mutate(
    Contrast = recode(
      contrast,
      "ShortTermPD_vs_Control" = "ShortTermPD vs Control",
      "LongTermPD_vs_Control" = "LongTermPD vs Control",
      "LongTermPD_vs_ShortTermPD" = "LongTermPD vs ShortTermPD"
    )
  ) %>%
  transmute(
    `Cell type` = cell_type,
    Contrast,
    Upregulated = upregulated,
    Downregulated = downregulated,
    `Total DEGs` = total_DEGs
  ) %>%
  arrange(factor(`Cell type`, levels = c("HPMC", "HMEC1")),
          factor(Contrast, levels = c("ShortTermPD vs Control", "LongTermPD vs Control", "LongTermPD vs ShortTermPD")))

corrections <- tibble::tribble(
  ~Correction, ~`Implemented update`,
  "QC exclusion", "D18 and D20 removed from all downstream analyses.",
  "Sample annotation", "17_quant confirmed as ShortTermPD before filtering.",
  "Cell-type PCA", "Combined PCA generated for HPMC vs HMEC1.",
  "ST vs LT comparison", "LongTermPD vs ShortTermPD contrast added.",
  "Focused biology", "IL6/IL17/VEGF/NF-kB/STAT3/AP-1 target analysis added."
)

# Main assets.
pca_all <- copy_asset(file.path(results_dir, "01_QC_PCA", "PCA_all_retained_samples.png"))
focused_heatmap <- copy_asset(file.path(plot_dir, "focused_target_gene_heatmap_zscore.png"))
ssgsea_all <- copy_asset(file.path(source_report_asset_dir, "ssGSEA_all_retained_samples.png"))

# Supplementary assets, inserted one by one at readable size.
supplementary <- tibble(
  source = c(
    file.path(results_dir, "01_QC_PCA", c("PCA_HPMC_retained_samples.png", "PCA_HMEC1_retained_samples.png")),
    file.path(plot_dir, paste0("volcano_HPMC_", c("ShortTermPD_vs_Control", "LongTermPD_vs_Control", "LongTermPD_vs_ShortTermPD"), ".png")),
    file.path(plot_dir, paste0("volcano_HMEC1_", c("ShortTermPD_vs_Control", "LongTermPD_vs_Control", "LongTermPD_vs_ShortTermPD"), ".png")),
    file.path(plot_dir, paste0("DEG_barplot_HPMC_", c("ShortTermPD_vs_Control", "LongTermPD_vs_Control", "LongTermPD_vs_ShortTermPD"), ".png")),
    file.path(plot_dir, paste0("DEG_barplot_HMEC1_", c("ShortTermPD_vs_Control", "LongTermPD_vs_Control", "LongTermPD_vs_ShortTermPD"), ".png")),
    file.path(source_report_asset_dir, paste0("top_DEG_heatmap_HPMC_", c("ShortTermPD_vs_Control", "LongTermPD_vs_Control", "LongTermPD_vs_ShortTermPD"), ".png")),
    file.path(source_report_asset_dir, paste0("top_DEG_heatmap_HMEC1_", c("ShortTermPD_vs_Control", "LongTermPD_vs_Control", "LongTermPD_vs_ShortTermPD"), ".png")),
    file.path(source_report_asset_dir, c("ssGSEA_HPMC.png", "ssGSEA_HMEC1.png"))
  ),
  caption = c(
    "Supplementary Figure S1. PCA of retained HPMC samples.",
    "Supplementary Figure S2. PCA of retained HMEC1 samples.",
    "Supplementary Figure S3. HPMC ShortTermPD vs Control volcano plot.",
    "Supplementary Figure S4. HPMC LongTermPD vs Control volcano plot.",
    "Supplementary Figure S5. HPMC LongTermPD vs ShortTermPD volcano plot.",
    "Supplementary Figure S6. HMEC1 ShortTermPD vs Control volcano plot.",
    "Supplementary Figure S7. HMEC1 LongTermPD vs Control volcano plot.",
    "Supplementary Figure S8. HMEC1 LongTermPD vs ShortTermPD volcano plot.",
    "Supplementary Figure S9. HPMC ShortTermPD vs Control DEG barplot.",
    "Supplementary Figure S10. HPMC LongTermPD vs Control DEG barplot.",
    "Supplementary Figure S11. HPMC LongTermPD vs ShortTermPD DEG barplot.",
    "Supplementary Figure S12. HMEC1 ShortTermPD vs Control DEG barplot.",
    "Supplementary Figure S13. HMEC1 LongTermPD vs Control DEG barplot.",
    "Supplementary Figure S14. HMEC1 LongTermPD vs ShortTermPD DEG barplot.",
    "Supplementary Figure S15. HPMC ShortTermPD vs Control top-DEG heatmap.",
    "Supplementary Figure S16. HPMC LongTermPD vs Control top-DEG heatmap.",
    "Supplementary Figure S17. HPMC LongTermPD vs ShortTermPD top-DEG heatmap.",
    "Supplementary Figure S18. HMEC1 ShortTermPD vs Control top-DEG heatmap.",
    "Supplementary Figure S19. HMEC1 LongTermPD vs Control top-DEG heatmap.",
    "Supplementary Figure S20. HMEC1 LongTermPD vs ShortTermPD top-DEG heatmap.",
    "Supplementary Figure S21. ssGSEA Hallmark heatmap for HPMC.",
    "Supplementary Figure S22. ssGSEA Hallmark heatmap for HMEC1."
  )
) %>%
  mutate(asset = vapply(source, copy_asset, character(1)))

supplementary_figures <- sum(file.exists(supplementary$asset))

if (length(missing_files) > 0) {
  warning("Missing files detected before rendering:\n", paste(unique(missing_files), collapse = "\n"))
}

# ---- Formatted RMarkdown source --------------------------------------------

rmd_lines <- c(
  "---",
  "title: \"ExpandPD RNA-seq Revised Analysis Report\"",
  "subtitle: \"Update after sample QC correction and meeting feedback\"",
  "output:",
  "  word_document:",
  "    toc: true",
  "    number_sections: true",
  "  pdf_document:",
  "    toc: true",
  "    number_sections: true",
  "fontsize: 11pt",
  "geometry: margin=2cm",
  "papersize: a4",
  "---",
  "",
  "```{r setup, include=FALSE}",
  "knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE, fig.align = 'center')",
  "library(readr); library(dplyr); library(knitr)",
  "asset_dir <- 'assets'",
  "sample_compact <- tibble::tribble(",
  "  ~`Cell type`, ~Control, ~ShortTermPD, ~LongTermPD, ~Total,",
  "  'HPMC', 3, 2, 3, 8,",
  "  'HMEC1', 3, 3, 2, 8,",
  "  'Total', 6, 5, 5, 16",
  ")",
  "corrections <- tibble::tribble(",
  "  ~Correction, ~`Implemented update`,",
  "  'QC exclusion', 'D18 and D20 removed from all downstream analyses.',",
  "  'Sample annotation', '17_quant confirmed as ShortTermPD before filtering.',",
  "  'Cell-type PCA', 'Combined PCA generated for HPMC vs HMEC1.',",
  "  'ST vs LT comparison', 'LongTermPD vs ShortTermPD contrast added.',",
  "  'Focused biology', 'IL6/IL17/VEGF/NF-kB/STAT3/AP-1 target analysis added.'",
  ")",
  "deg_summary <- tibble::tribble(",
  "  ~`Cell type`, ~Contrast, ~Upregulated, ~Downregulated, ~`Total DEGs`,",
  "  'HPMC', 'ShortTermPD vs Control', 453, 432, 885,",
  "  'HPMC', 'LongTermPD vs Control', 365, 572, 937,",
  "  'HPMC', 'LongTermPD vs ShortTermPD', 81, 110, 191,",
  "  'HMEC1', 'ShortTermPD vs Control', 170, 267, 437,",
  "  'HMEC1', 'LongTermPD vs Control', 188, 199, 387,",
  "  'HMEC1', 'LongTermPD vs ShortTermPD', 24, 2, 26",
  ")",
  "```",
  "",
  "# Executive summary",
  "",
  "This revised report updates the previous ExpandPD RNA-seq analysis after the requested sample QC correction and meeting feedback. D18 and D20 were removed before downstream analysis, sample annotation was checked, DESeq2 objects were rebuilt, HPMC and HMEC1 were analyzed independently, the LongTermPD vs ShortTermPD contrast was added, and focused IL6/IL17/VEGF/NF-kB/STAT3/AP-1 biology was summarized.",
  "",
  "# Requested corrections and implemented updates",
  "",
  "```{r corrections-table}",
  "knitr::kable(corrections)",
  "```",
  "",
  "The removed samples were 07_quant, 08_quant, 17_quant and 18_quant because they correspond to D18/D20 in HPMC and HMEC1.",
  "",
  "# Updated sample structure",
  "",
  "```{r compact-sample-table}",
  "knitr::kable(sample_compact)",
  "```",
  "",
  "The full final sample table is available in the supplementary Excel workbook.",
  "",
  "# Updated methodology",
  "",
  "Salmon quantification files were imported with tximport and summarized at gene level. D18 and D20 were filtered before all downstream analyses. DESeq2 was used for normalization and differential expression, PCA was performed after variance-stabilizing transformation, and ssGSEA used selected Hallmark gene sets. Separate models were fitted for HPMC and HMEC1 with ShortTermPD vs Control, LongTermPD vs Control and LongTermPD vs ShortTermPD contrasts.",
  "",
  "# PCA and quality control",
  "",
  "```{r fig-pca-all, fig.cap='Figure 1. PCA of all retained samples after QC correction.', out.width='6.0in'}",
  "knitr::include_graphics(file.path(asset_dir, 'PCA_all_retained_samples.png'))",
  "```",
  "",
  "The combined PCA supports clear transcriptomic separation between HPMC and HMEC1 and supports independent downstream analysis by cell type.",
  "",
  "# Differential expression analysis",
  "",
  "```{r deg-summary-table}",
  "knitr::kable(deg_summary)",
  "```",
  "",
  "The DEG summary suggests a stronger transcriptional response in HPMC than in HMEC1, while the LongTermPD vs ShortTermPD contrast directly addresses the requested ST vs LT comparison.",
  "",
  "# Focused ExpandPD target-gene analysis",
  "",
  "```{r fig-focused-heatmap, fig.cap='Figure 3. Focused ExpandPD target-gene z-score heatmap.', out.width='6.2in'}",
  "knitr::include_graphics(file.path(asset_dir, 'focused_target_gene_heatmap_zscore.png'))",
  "```",
  "",
  "The focused target-gene heatmap is consistent with inflammatory, angiogenic, adhesion-associated and remodeling signatures involving IL-6/JAK/STAT3, IL-17-related inflammation, VEGF/angiogenesis, NF-kB/AP-1-associated regulation, VCAM1 and ICAM1.",
  "",
  "# Pathway-level analysis by ssGSEA",
  "",
  "```{r fig-ssgsea-all, fig.cap='Figure 4. ssGSEA Hallmark heatmap for all retained samples.', out.width='6.2in'}",
  "knitr::include_graphics(file.path(asset_dir, 'ssGSEA_all_retained_samples.png'))",
  "```",
  "",
  "The selected Hallmark pathways include IL6/JAK/STAT3, TNFA/NF-kB, inflammatory response, angiogenesis, hypoxia, epithelial mesenchymal transition, complement, and interferon responses.",
  "",
  "# Biological interpretation",
  "",
  "The revised RNA-seq results suggest that ShortTermPD and LongTermPD conditions induce distinct transcriptional and pathway-level responses in HPMC and HMEC1. These observations are consistent with inflammatory and angiogenic processes relevant to the manuscript, while avoiding direct causal interpretation.",
  "",
  "# Limitations",
  "",
  "After QC exclusion, some groups contain only two biological replicates; therefore, differential expression results should be interpreted cautiously and integrated with qPCR, ELISA and functional cell assay data.",
  "",
  "# Conclusion",
  "",
  "The requested corrections were implemented. D18 and D20 were removed from downstream analyses, HPMC and HMEC1 remained clearly separated at the transcriptomic level, the LongTermPD vs ShortTermPD comparison was added, and focused pathway analysis highlights inflammatory and angiogenesis-associated signatures relevant to the ExpandPD manuscript.",
  "",
  "# Supplementary files",
  "",
  "Full tables are available in `Results/revised_analysis/20260616_183833/07_Tables/ExpandPD_revised_analysis_tables.xlsx`.",
  "",
  "# Supplementary figures",
  "",
  "Supplementary figures include cell-type-specific PCA, individual volcano plots, individual DEG barplots, top-DEG heatmaps and cell-type-specific ssGSEA heatmaps. They are stored in the formatted report asset folder and inserted one by one in the rendered DOCX/PDF."
)

writeLines(rmd_lines, rmd_code_path)
invisible(file.copy(rmd_code_path, rmd_formatted_path, overwrite = TRUE))

# ---- DOCX helpers -----------------------------------------------------------

page <- prop_section(
  page_size = page_size(width = 8.27, height = 11.69, orient = "portrait"),
  page_margins = page_mar(top = 0.79, bottom = 0.79, left = 0.79, right = 0.79)
)

ft_clean <- function(x) {
  flextable(x) %>%
    flextable::theme_booktabs() %>%
    flextable::fontsize(size = 9.5, part = "all") %>%
    flextable::bold(part = "header") %>%
    flextable::autofit()
}

add_pars <- function(doc, paragraphs) {
  for (p in paragraphs) doc <- body_add_par(doc, p, style = "Normal")
  doc
}

add_caption <- function(doc, caption) {
  body_add_par(doc, caption, style = "Image Caption")
}

add_fig <- function(doc, path, caption, width = 6.2, height = NULL, supplement = FALSE) {
  if (!file.exists(path)) {
    missing_files <<- c(missing_files, path)
    return(doc)
  }
  if (is.null(height)) {
    info <- magick::image_info(magick::image_read(path))
    height <- width * info$height[1] / info$width[1]
    height <- min(height, 7.2)
  }
  if (supplement) supplementary_figures <<- supplementary_figures + 0L
  doc <- body_add_img(doc, src = path, width = width, height = height)
  add_caption(doc, caption)
}

doc <- read_docx()
doc <- body_set_default_section(doc, page)
doc <- body_add_par(doc, "ExpandPD RNA-seq Revised Analysis Report", style = "heading 1")
doc <- body_add_par(doc, "Update after sample QC correction and meeting feedback", style = "centered")
doc <- body_add_par(doc, paste0("Run ID: ", run_id), style = "Normal")

doc <- body_add_par(doc, "1. Executive summary", style = "heading 1")
doc <- add_pars(doc, c(
  "This revised report updates the previous ExpandPD RNA-seq analysis after the requested sample QC correction and meeting feedback.",
  "The main updates were exclusion of D18 and D20, confirmation of sample annotation including 17_quant, rebuilding of DESeq2 objects after filtering, independent HPMC and HMEC1 re-analysis, addition of LongTermPD vs ShortTermPD, and focused evaluation of IL6/IL17/VEGF/NF-kB/STAT3/AP-1 related biology."
))

doc <- body_add_par(doc, "2. Requested corrections and implemented updates", style = "heading 1")
doc <- body_add_flextable(doc, ft_clean(corrections))
doc <- add_pars(doc, "The removed samples were 07_quant, 08_quant, 17_quant and 18_quant because they correspond to D18/D20 in HPMC and HMEC1.")

doc <- body_add_par(doc, "3. Updated sample structure", style = "heading 1")
doc <- body_add_flextable(doc, ft_clean(sample_compact))
doc <- add_pars(doc, "The full final sample table is available in the supplementary Excel workbook.")

doc <- body_add_par(doc, "4. Updated methodology", style = "heading 1")
doc <- add_pars(doc, c(
  "Salmon quantification files were imported with tximport and summarized at gene level. D18 and D20 were filtered before all downstream analyses.",
  "DESeq2 was used for normalization and differential expression, PCA was performed after variance-stabilizing transformation, and ssGSEA used selected Hallmark gene sets.",
  "Separate DESeq2 models were fitted for HPMC and HMEC1 with ShortTermPD vs Control, LongTermPD vs Control and LongTermPD vs ShortTermPD contrasts."
))

doc <- body_add_par(doc, "5. PCA and quality control", style = "heading 1")
doc <- add_fig(doc, pca_all, "Figure 1. PCA of all retained samples after QC correction.", width = 6.0)
doc <- add_pars(doc, "The combined PCA supports clear transcriptomic separation between HPMC and HMEC1 and supports independent downstream analysis by cell type.")

doc <- body_add_par(doc, "6. Differential expression analysis", style = "heading 1")
doc <- body_add_flextable(doc, ft_clean(deg_summary))
doc <- add_caption(doc, "Figure 2. DEG summary table.")
doc <- add_pars(doc, "The DEG summary suggests a stronger transcriptional response in HPMC than in HMEC1, while the LongTermPD vs ShortTermPD contrast directly addresses the requested ST vs LT comparison.")

doc <- body_add_par(doc, "7. Focused ExpandPD target-gene analysis", style = "heading 1")
doc <- add_fig(doc, focused_heatmap, "Figure 3. Focused ExpandPD target-gene z-score heatmap.", width = 6.2)
doc <- add_pars(doc, "The focused target-gene heatmap is consistent with inflammatory, angiogenic, adhesion-associated and remodeling signatures involving IL-6/JAK/STAT3, IL-17-related inflammation, VEGF/angiogenesis, NF-kB/AP-1-associated regulation, VCAM1 and ICAM1.")

doc <- body_add_par(doc, "8. Pathway-level analysis by ssGSEA", style = "heading 1")
doc <- add_fig(doc, ssgsea_all, "Figure 4. ssGSEA Hallmark heatmap for all retained samples.", width = 6.2)
doc <- add_pars(doc, "The selected Hallmark pathways include IL6/JAK/STAT3, TNFA/NF-kB, inflammatory response, angiogenesis, hypoxia, epithelial mesenchymal transition, complement, and interferon responses.")

doc <- body_add_par(doc, "9. Biological interpretation", style = "heading 1")
doc <- add_pars(doc, "The revised RNA-seq results suggest that ShortTermPD and LongTermPD conditions induce distinct transcriptional and pathway-level responses in HPMC and HMEC1. These observations are consistent with inflammatory and angiogenic processes relevant to the manuscript, while avoiding direct causal interpretation.")

doc <- body_add_par(doc, "10. Limitations", style = "heading 1")
doc <- add_pars(doc, "After QC exclusion, some groups contain only two biological replicates; therefore, differential expression results should be interpreted cautiously and integrated with qPCR, ELISA and functional cell assay data.")

doc <- body_add_par(doc, "11. Conclusion", style = "heading 1")
doc <- add_pars(doc, "The requested corrections were implemented. D18 and D20 were removed from downstream analyses, HPMC and HMEC1 remained clearly separated at the transcriptomic level, the LongTermPD vs ShortTermPD comparison was added, and focused pathway analysis highlights inflammatory and angiogenesis-associated signatures relevant to the ExpandPD manuscript.")

doc <- body_add_par(doc, "12. Supplementary files", style = "heading 1")
doc <- add_pars(doc, paste0("Full tables are available in: ", file.path(table_dir, "ExpandPD_revised_analysis_tables.xlsx")))
doc <- body_add_par(doc, "Supplementary figures", style = "heading 2")
for (i in seq_len(nrow(supplementary))) {
  width <- if (grepl("volcano|heatmap|ssGSEA|PCA", supplementary$asset[i])) 6.2 else 4.8
  doc <- add_fig(doc, supplementary$asset[i], supplementary$caption[i], width = width, supplement = TRUE)
}

print(doc, target = docx_path)

# ---- Direct PDF rendering ---------------------------------------------------

wrap <- function(x, width = 92) paste(strwrap(x, width = width), collapse = "\n")

draw_text <- function(title, paragraphs) {
  grid.newpage()
  grid.text(title, x = 0.07, y = 0.95, just = c("left", "top"), gp = gpar(fontsize = 16, fontface = "bold"))
  y <- 0.88
  for (p in paragraphs) {
    txt <- wrap(p)
    grid.text(txt, x = 0.07, y = y, just = c("left", "top"), gp = gpar(fontsize = 10.5, lineheight = 1.15))
    y <- y - 0.05 * (length(strwrap(p, width = 92)) + 1)
  }
}

draw_table <- function(title, x, caption = NULL) {
  grid.newpage()
  grid.text(title, x = 0.07, y = 0.95, just = c("left", "top"), gp = gpar(fontsize = 15, fontface = "bold"))
  tg <- gridExtra::tableGrob(x, rows = NULL, theme = gridExtra::ttheme_minimal(base_size = 8))
  grid.draw(editGrob(tg, vp = viewport(x = 0.5, y = 0.55, width = 0.86, height = 0.58)))
  if (!is.null(caption)) grid.text(wrap(caption, 96), x = 0.07, y = 0.18, just = c("left", "top"), gp = gpar(fontsize = 9))
}

draw_image <- function(title, path, caption, width = 0.82, height = 0.64) {
  grid.newpage()
  grid.text(title, x = 0.07, y = 0.95, just = c("left", "top"), gp = gpar(fontsize = 15, fontface = "bold"))
  img <- png::readPNG(path)
  grid.raster(img, x = 0.5, y = 0.55, width = width, height = height, interpolate = TRUE)
  grid.text(wrap(caption, 100), x = 0.07, y = 0.16, just = c("left", "top"), gp = gpar(fontsize = 9))
}

pdf(pdf_path, width = 8.27, height = 11.69, onefile = TRUE)
draw_text("ExpandPD RNA-seq Revised Analysis Report", c(
  "Update after sample QC correction and meeting feedback.",
  "This formatted report uses a compact main structure with four primary report items and a supplementary figure section."
))
draw_text("1. Executive summary", c(
  "This revised report updates the previous ExpandPD RNA-seq analysis after the requested sample QC correction and meeting feedback.",
  "The main updates were exclusion of D18 and D20, confirmation of sample annotation including 17_quant, rebuilding of DESeq2 objects after filtering, independent HPMC and HMEC1 re-analysis, addition of LongTermPD vs ShortTermPD, and focused evaluation of IL6/IL17/VEGF/NF-kB/STAT3/AP-1 related biology."
))
draw_table("2. Requested corrections and implemented updates", corrections, "The removed samples were 07_quant, 08_quant, 17_quant and 18_quant because they correspond to D18/D20 in HPMC and HMEC1.")
draw_table("3. Updated sample structure", sample_compact, "The full final sample table is available in the supplementary Excel workbook.")
draw_text("4. Updated methodology", c(
  "Salmon quantification files were imported with tximport and summarized at gene level. D18 and D20 were filtered before all downstream analyses.",
  "DESeq2 was used for normalization and differential expression, PCA was performed after variance-stabilizing transformation, and ssGSEA used selected Hallmark gene sets.",
  "Separate DESeq2 models were fitted for HPMC and HMEC1 with ShortTermPD vs Control, LongTermPD vs Control and LongTermPD vs ShortTermPD contrasts."
))
draw_image("5. PCA and quality control", pca_all, "Figure 1. PCA of all retained samples after QC correction.", height = 0.62)
draw_table("6. Differential expression analysis", deg_summary, "Figure 2. DEG summary table.")
draw_image("7. Focused ExpandPD target-gene analysis", focused_heatmap, "Figure 3. Focused ExpandPD target-gene z-score heatmap.", height = 0.62)
draw_image("8. Pathway-level analysis by ssGSEA", ssgsea_all, "Figure 4. ssGSEA Hallmark heatmap for all retained samples.", height = 0.60)
draw_text("9. Biological interpretation", "The revised RNA-seq results suggest that ShortTermPD and LongTermPD conditions induce distinct transcriptional and pathway-level responses in HPMC and HMEC1. These observations are consistent with inflammatory and angiogenic processes relevant to the manuscript, while avoiding direct causal interpretation.")
draw_text("10. Limitations", "After QC exclusion, some groups contain only two biological replicates; therefore, differential expression results should be interpreted cautiously and integrated with qPCR, ELISA and functional cell assay data.")
draw_text("11. Conclusion", "The requested corrections were implemented. D18 and D20 were removed from downstream analyses, HPMC and HMEC1 remained clearly separated at the transcriptomic level, the LongTermPD vs ShortTermPD comparison was added, and focused pathway analysis highlights inflammatory and angiogenesis-associated signatures relevant to the ExpandPD manuscript.")
draw_text("12. Supplementary files", paste0("Full tables are available in: ", file.path(table_dir, "ExpandPD_revised_analysis_tables.xlsx")))
for (i in seq_len(nrow(supplementary))) {
  draw_image("Supplementary figures", supplementary$asset[i], supplementary$caption[i], height = if (grepl("barplot", supplementary$asset[i])) 0.52 else 0.66)
}
dev.off()

stopifnot(file.exists(docx_path), file.exists(pdf_path), file.exists(rmd_formatted_path))

cat("\nFORMATTED REPORT COMPLETE\n")
cat("Formatted DOCX: ", docx_path, "\n", sep = "")
cat("Formatted PDF: ", pdf_path, "\n", sep = "")
cat("Main figures: ", main_figures, "\n", sep = "")
cat("Supplementary figures: ", supplementary_figures, "\n", sep = "")
cat("Missing files: ", ifelse(length(unique(missing_files)) == 0, "none", paste(unique(missing_files), collapse = "; ")), "\n", sep = "")
