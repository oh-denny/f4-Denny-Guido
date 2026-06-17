# Focused ExpandPD target-gene heatmap.
# Uses revised DESeq2 objects from run 20260616_183833 and writes only the new
# heatmap PDF/PNG plus the matrix used for plotting.

suppressPackageStartupMessages({
  library(DESeq2)
  library(readr)
  library(dplyr)
  library(tibble)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

run_id <- "20260616_183833"

object_dir <- file.path("Objects", "revised_analysis", run_id)
plot_dir <- file.path("Plots", "revised_analysis", run_id)
table_dir <- file.path("Tables", "revised_analysis", run_id)

pdf_path <- file.path(plot_dir, "focused_target_gene_heatmap_zscore.pdf")
png_path <- file.path(plot_dir, "focused_target_gene_heatmap_zscore.png")
matrix_path <- file.path(table_dir, "focused_target_gene_heatmap_zscore_matrix.csv")

target_genes <- c(
  "IL6", "CXCL8", "IL17A", "IL17RA", "IL17RC", "VEGFA", "VCAM1", "ICAM1",
  "STAT3", "FOS", "NFKB1", "NFKBIA", "CCL2", "CXCL1", "CXCL2", "TGFB1",
  "MMP2", "MMP9"
)

dds_hpmc <- readRDS(file.path(object_dir, "dds_hpmc_revised.rds"))
dds_hmec1 <- readRDS(file.path(object_dir, "dds_hmec1_revised.rds"))
gene_annot <- read_csv(file.path(table_dir, "gene_annotation_for_counts.csv"), show_col_types = FALSE)
final_samples <- read_csv(file.path(table_dir, "final_sample_table.csv"), show_col_types = FALSE) %>%
  mutate(
    group1 = factor(group1, levels = c("HPMC", "HMEC1")),
    group2 = factor(group2, levels = c("Control", "ShortTermPD", "LongTermPD"))
  ) %>%
  arrange(group1, group2)

target_gene_ids <- gene_annot %>%
  filter(gene_symbol %in% target_genes) %>%
  distinct(gene_id, gene_symbol) %>%
  arrange(match(gene_symbol, target_genes))

missing_target_genes <- setdiff(target_genes, target_gene_ids$gene_symbol)
if (length(missing_target_genes) > 0) {
  message("Missing target genes excluded: ", paste(missing_target_genes, collapse = ", "))
}

normalized_hpmc <- counts(dds_hpmc, normalized = TRUE)
normalized_hmec1 <- counts(dds_hmec1, normalized = TRUE)

normalized_all <- matrix(
  NA_real_,
  nrow = length(unique(target_gene_ids$gene_id)),
  ncol = nrow(final_samples),
  dimnames = list(unique(target_gene_ids$gene_id), final_samples$sample)
)

hpmc_ids <- intersect(rownames(normalized_all), rownames(normalized_hpmc))
hmec1_ids <- intersect(rownames(normalized_all), rownames(normalized_hmec1))

normalized_all[hpmc_ids, colnames(normalized_hpmc)] <- normalized_hpmc[hpmc_ids, , drop = FALSE]
normalized_all[hmec1_ids, colnames(normalized_hmec1)] <- normalized_hmec1[hmec1_ids, , drop = FALSE]

keep_gene <- rowSums(!is.na(normalized_all)) > 0
normalized_all <- normalized_all[keep_gene, final_samples$sample, drop = FALSE]

gene_symbols <- target_gene_ids$gene_symbol[match(rownames(normalized_all), target_gene_ids$gene_id)]
rownames(normalized_all) <- make.unique(gene_symbols)

log2_mat <- log2(normalized_all + 1)
z_mat <- t(scale(t(log2_mat)))
z_mat[is.na(z_mat)] <- 0

matrix_tbl <- as.data.frame(z_mat) %>%
  rownames_to_column("gene_symbol")

write_csv(matrix_tbl, matrix_path)

cell_cols <- c("HPMC" = "#6A4C93", "HMEC1" = "#E07A32")
group_cols <- c("Control" = "#207245", "ShortTermPD" = "#3156A3", "LongTermPD" = "#A33A3A")

top_annot <- HeatmapAnnotation(
  Cell_type = final_samples$group1,
  Group = final_samples$group2,
  col = list(Cell_type = cell_cols, Group = group_cols),
  annotation_name_side = "left",
  simple_anno_size = unit(4, "mm")
)

ht <- Heatmap(
  z_mat,
  name = "z-score",
  col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
  top_annotation = top_annot,
  column_split = interaction(final_samples$group1, final_samples$group2, drop = TRUE, sep = " | "),
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_names_gp = gpar(fontsize = 9),
  column_names_gp = gpar(fontsize = 7),
  column_names_rot = 45,
  column_title = "Focused ExpandPD target genes",
  heatmap_legend_param = list(title = "Gene\nz-score")
)

pdf(pdf_path, width = 10, height = 7)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()

png(png_path, width = 3000, height = 2100, res = 300)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()

stopifnot(file.exists(pdf_path), file.exists(png_path), file.exists(matrix_path))

cat("\nFOCUSED TARGET HEATMAP COMPLETE\n")
cat("PDF: ", pdf_path, "\n", sep = "")
cat("PNG: ", png_path, "\n", sep = "")
cat("Matrix: ", matrix_path, "\n", sep = "")
cat("Genes plotted: ", nrow(z_mat), "\n", sep = "")
cat("Samples plotted: ", ncol(z_mat), "\n", sep = "")

