# Revised analysis after meeting
# Excludes donor/sample labels D18 and D20 before all downstream analyses.

suppressPackageStartupMessages({
  library(DESeq2)
  library(readxl)
  library(tidyverse)
  library(ggplot2)
  library(ggrepel)
  library(ComplexHeatmap)
  library(circlize)
  library(GSVA)
  library(msigdbr)
  library(grid)
})

set.seed(123)

# ---- Output folders ---------------------------------------------------------

run_id <- format(Sys.time(), "%Y%m%d_%H%M%S")
object_dir <- file.path("Objects", "revised_analysis", run_id)
plot_dir <- file.path("Plots", "revised_analysis", run_id)
table_dir <- file.path("Tables", "revised_analysis", run_id)

dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

generated_objects <- character()
generated_plots <- character()
generated_tables <- character()

record_object <- function(path) {
  generated_objects <<- c(generated_objects, path)
  path
}

record_plot <- function(path) {
  generated_plots <<- c(generated_plots, path)
  path
}

record_table <- function(path) {
  generated_tables <<- c(generated_tables, path)
  path
}

save_csv <- function(x, path) {
  readr::write_csv(x, record_table(path))
}

save_rds <- function(x, path) {
  saveRDS(x, record_object(path))
}

save_plot <- function(plot, stem, width = 7, height = 5) {
  png_path <- record_plot(file.path(plot_dir, paste0(stem, ".png")))
  pdf_path <- record_plot(file.path(plot_dir, paste0(stem, ".pdf")))
  ggsave(png_path, plot, width = width, height = height, dpi = 300)
  ggsave(pdf_path, plot, width = width, height = height)
}

save_heatmap_pdf <- function(ht, stem, width = 8, height = 7) {
  pdf_path <- record_plot(file.path(plot_dir, paste0(stem, ".pdf")))
  pdf(pdf_path, width = width, height = height)
  draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
  dev.off()
}

# ---- Load original objects --------------------------------------------------

counts_df <- readRDS(file.path("Objects", "counts_df.rds"))
samples_original <- readRDS(file.path("Objects", "samples.rds"))
metadata_xlsx <- readxl::read_xlsx(file.path("Objects", "metadata.xlsx"), sheet = "Sheet1")
tx2gene <- readRDS(file.path("Objects", "tx2gene.rds"))

stopifnot(all(c("quants", "group1", "group2", "group3", "group4", "sample") %in% names(samples_original)))
stopifnot(all(c("quants", "group1", "group2", "group3", "group4") %in% names(metadata_xlsx)))

metadata_xlsx <- metadata_xlsx %>%
  mutate(quants = as.character(quants))

samples_original <- samples_original %>%
  mutate(
    quants = as.character(quants),
    group1 = as.character(group1),
    group2 = as.character(group2),
    group3 = as.character(group3),
    group4 = as.character(group4),
    sample = as.character(sample)
  )

# Confirm that sample 17_quant is ShortTermPD before filtering. It corresponds
# to D18_Stimulated and is intentionally excluded below.
stopifnot(samples_original$group2[samples_original$sample == "17_quant"] == "ShortTermPD")
stopifnot(samples_original$group3[samples_original$sample == "16_quant"] == "D17_Stimulated")

excluded_samples <- c("07_quant", "08_quant", "17_quant", "18_quant")
excluded_check <- samples_original %>%
  filter(sample %in% excluded_samples) %>%
  select(sample, group1, group2, group3, group4)

expected_excluded <- tibble::tribble(
  ~sample,    ~group1, ~group2,       ~group3,
  "07_quant", "HPMC",  "ShortTermPD", "D18",
  "08_quant", "HPMC",  "LongTermPD",  "D20",
  "17_quant", "HMEC1", "ShortTermPD", "D18_Stimulated",
  "18_quant", "HMEC1", "LongTermPD",  "D20_Stimulated"
)

stopifnot(nrow(excluded_check) == 4)
stopifnot(all(expected_excluded$sample %in% excluded_check$sample))
stopifnot(all(expected_excluded$group3[match(excluded_check$sample, expected_excluded$sample)] == excluded_check$group3))

samples <- samples_original %>%
  filter(!sample %in% excluded_samples) %>%
  mutate(
    group1 = factor(group1, levels = c("HPMC", "HMEC1")),
    group2 = factor(group2, levels = c("Control", "ShortTermPD", "LongTermPD")),
    group4 = factor(group4)
  ) %>%
  arrange(match(sample, colnames(counts_df)))

stopifnot(nrow(samples) == 16)
stopifnot(all(samples$sample %in% colnames(counts_df)))

expected_cell_group <- matrix(
  c(3, 2, 3,
    3, 3, 2),
  nrow = 2,
  byrow = TRUE,
  dimnames = list(
    group1 = c("HPMC", "HMEC1"),
    group2 = c("Control", "ShortTermPD", "LongTermPD")
  )
)

observed_cell_group <- with(samples, table(group1, group2))
stopifnot(identical(dimnames(observed_cell_group), dimnames(expected_cell_group)))
stopifnot(all(unclass(observed_cell_group) == expected_cell_group))
stopifnot(identical(as.integer(table(samples$group2)), c(6L, 5L, 5L)))

counts_filtered <- counts_df[, samples$sample, drop = FALSE]
stopifnot(identical(colnames(counts_filtered), samples$sample))

save_csv(samples, file.path(table_dir, "final_sample_table.csv"))
save_csv(as.data.frame(observed_cell_group) %>% rename(cell_type = group1, group = group2, n = Freq),
         file.path(table_dir, "sample_counts_by_cell_type_and_group.csv"))
save_rds(samples, file.path(object_dir, "samples_revised_filtered.rds"))
save_rds(counts_filtered, file.path(object_dir, "counts_df_revised_filtered.rds"))

# ---- Gene annotation --------------------------------------------------------

gene_annot <- tx2gene %>%
  transmute(
    gene_id = as.character(gene_id),
    gene_id_clean = sub("\\..*$", "", gene_id),
    gene_symbol = as.character(gene_name)
  ) %>%
  distinct(gene_id, gene_id_clean, gene_symbol)

gene_annot_clean <- gene_annot %>%
  group_by(gene_id_clean) %>%
  summarise(gene_symbol = first(na.omit(gene_symbol)), .groups = "drop")

count_gene_annot <- tibble(
  gene_id = rownames(counts_df),
  gene_id_clean = sub("\\..*$", "", rownames(counts_df))
) %>%
  left_join(gene_annot_clean, by = "gene_id_clean")

save_csv(count_gene_annot, file.path(table_dir, "gene_annotation_for_counts.csv"))

target_genes <- c(
  "IL6", "CXCL8", "IL17A", "IL17RA", "IL17RC", "VEGFA", "VCAM1", "ICAM1",
  "STAT3", "FOS", "JUN", "NFKB1", "NFKBIA", "CCL2", "CXCL1", "CXCL2",
  "TGFB1", "SERPINE1", "MMP2", "MMP9"
)

target_gene_ids <- count_gene_annot %>%
  filter(gene_symbol %in% target_genes, gene_id %in% rownames(counts_filtered)) %>%
  distinct(gene_id, gene_symbol)

missing_target_genes <- setdiff(target_genes, unique(target_gene_ids$gene_symbol))
save_csv(tibble(missing_target_gene = missing_target_genes),
         file.path(table_dir, "target_genes_missing_from_counts.csv"))

# ---- DESeq2 helpers ---------------------------------------------------------

make_dds <- function(cell_type = NULL) {
  sample_tbl <- samples
  count_mat <- counts_filtered

  if (!is.null(cell_type)) {
    sample_tbl <- sample_tbl %>% filter(group1 == cell_type)
    count_mat <- count_mat[, sample_tbl$sample, drop = FALSE]
  }

  sample_tbl <- sample_tbl %>%
    mutate(group2 = droplevels(group2), group1 = droplevels(group1))

  dds <- DESeqDataSetFromMatrix(
    countData = as.matrix(round(count_mat)),
    colData = as.data.frame(sample_tbl),
    design = ~ group2
  )

  smallest_group_size <- min(table(sample_tbl$group2))
  keep <- rowSums(counts(dds) >= 10) >= smallest_group_size
  dds <- dds[keep, ]
  dds <- DESeq(dds)
  dds
}

dds_hpmc <- make_dds("HPMC")
dds_hmec1 <- make_dds("HMEC1")

save_rds(dds_hpmc, file.path(object_dir, "dds_hpmc_revised.rds"))
save_rds(dds_hmec1, file.path(object_dir, "dds_hmec1_revised.rds"))

# Combined retained-sample object for PCA and ssGSEA only.
dds_all <- DESeqDataSetFromMatrix(
  countData = as.matrix(round(counts_filtered)),
  colData = as.data.frame(samples),
  design = ~ group1 + group2
)
keep_all <- rowSums(counts(dds_all) >= 10) >= min(table(samples$group2))
dds_all <- dds_all[keep_all, ]
save_rds(dds_all, file.path(object_dir, "dds_all_revised_for_pca_ssgsea.rds"))

# ---- PCA plots --------------------------------------------------------------

group_cols <- c("Control" = "#207245", "ShortTermPD" = "#3156A3", "LongTermPD" = "#A33A3A")
cell_cols <- c("HPMC" = "#6A4C93", "HMEC1" = "#E07A32")

make_pca_df <- function(dds, color_var = "group2") {
  vsd <- vst(dds, blind = TRUE)
  mat <- assay(vsd)
  pca <- prcomp(t(mat), scale. = TRUE)
  explained <- round((pca$sdev^2 / sum(pca$sdev^2)) * 100, 1)

  as.data.frame(pca$x) %>%
    rownames_to_column("sample") %>%
    left_join(as.data.frame(colData(dds)) %>% rownames_to_column("sample_row"), by = c("sample" = "sample_row")) %>%
    mutate(
      pc1_label = paste0("PC1 (", explained[1], "%)"),
      pc2_label = paste0("PC2 (", explained[2], "%)")
    )
}

pca_all_df <- make_pca_df(dds_all)
pca_all <- ggplot(pca_all_df, aes(PC1, PC2, color = group1, shape = group2, label = sample)) +
  geom_point(size = 3, alpha = 0.9) +
  ggrepel::geom_text_repel(size = 3, max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = cell_cols, name = "Cell type") +
  labs(x = unique(pca_all_df$pc1_label), y = unique(pca_all_df$pc2_label), shape = "Group",
       title = "PCA: all retained samples") +
  theme_test(base_size = 13) +
  theme(legend.position = "right")

save_plot(pca_all, "PCA_all_retained_samples", width = 8, height = 6)
save_csv(pca_all_df, file.path(table_dir, "PCA_all_retained_samples_coordinates.csv"))

make_cell_pca_plot <- function(dds, cell_type) {
  pca_df <- make_pca_df(dds)
  p <- ggplot(pca_df, aes(PC1, PC2, color = group2, label = sample)) +
    geom_point(size = 3, alpha = 0.9) +
    ggrepel::geom_text_repel(size = 3, max.overlaps = Inf, show.legend = FALSE) +
    scale_color_manual(values = group_cols, name = "Group") +
    labs(x = unique(pca_df$pc1_label), y = unique(pca_df$pc2_label),
         title = paste0("PCA: ", cell_type, " retained samples")) +
    theme_test(base_size = 13) +
    theme(legend.position = "right")
  save_plot(p, paste0("PCA_", cell_type, "_retained_samples"), width = 7, height = 5.5)
  save_csv(pca_df, file.path(table_dir, paste0("PCA_", cell_type, "_coordinates.csv")))
}

make_cell_pca_plot(dds_hpmc, "HPMC")
make_cell_pca_plot(dds_hmec1, "HMEC1")

# ---- DESeq2 contrasts and plots --------------------------------------------

contrast_specs <- list(
  ShortTermPD_vs_Control = c("group2", "ShortTermPD", "Control"),
  LongTermPD_vs_Control = c("group2", "LongTermPD", "Control"),
  LongTermPD_vs_ShortTermPD = c("group2", "LongTermPD", "ShortTermPD")
)

result_to_table <- function(res, contrast_name) {
  as.data.frame(res) %>%
    rownames_to_column("gene_id") %>%
    left_join(count_gene_annot %>% select(gene_id, gene_symbol), by = "gene_id") %>%
    mutate(
      contrast = contrast_name,
      status = case_when(
        !is.na(padj) & padj < 0.05 & log2FoldChange > 0 ~ "Up",
        !is.na(padj) & padj < 0.05 & log2FoldChange < 0 ~ "Down",
        TRUE ~ "NS"
      )
    ) %>%
    arrange(padj, pvalue)
}

make_volcano <- function(res_tbl, cell_type, contrast_name) {
  label_tbl <- res_tbl %>%
    filter(status != "NS", !is.na(gene_symbol), !is.na(padj)) %>%
    arrange(padj) %>%
    slice_head(n = 15)

  ggplot(res_tbl, aes(log2FoldChange, -log10(pvalue), color = status)) +
    geom_point(alpha = 0.65, size = 1.1, na.rm = TRUE) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey45") +
    geom_vline(xintercept = 0, linetype = 2, color = "grey45") +
    ggrepel::geom_text_repel(
      data = label_tbl,
      aes(label = gene_symbol),
      size = 2.8,
      max.overlaps = Inf,
      show.legend = FALSE
    ) +
    scale_color_manual(values = c("Down" = "#3156A3", "NS" = "grey75", "Up" = "#A33A3A")) +
    labs(
      title = paste(cell_type, contrast_name),
      x = "log2 fold change",
      y = "-log10(p-value)",
      color = NULL
    ) +
    theme_test(base_size = 12)
}

make_deg_barplot <- function(deg_counts, cell_type, contrast_name) {
  ggplot(deg_counts %>% filter(status != "NS"), aes(status, n, fill = status)) +
    geom_col(width = 0.65, alpha = 0.85) +
    geom_text(aes(label = n), vjust = -0.3, size = 4) +
    scale_fill_manual(values = c("Down" = "#3156A3", "Up" = "#A33A3A")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(title = paste(cell_type, contrast_name), x = NULL, y = "DEG count", fill = NULL) +
    theme_test(base_size = 12) +
    theme(legend.position = "none")
}

make_deg_heatmap <- function(dds, res_tbl, cell_type, contrast_name) {
  selected <- res_tbl %>%
    filter(!is.na(padj)) %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    filter(status != "NS") %>%
    slice_head(n = 50)

  if (nrow(selected) < 2) {
    selected <- res_tbl %>%
      filter(!is.na(pvalue)) %>%
      arrange(pvalue, desc(abs(log2FoldChange))) %>%
      slice_head(n = 50)
  }

  selected_ids <- intersect(selected$gene_id, rownames(dds))
  if (length(selected_ids) < 2) {
    return(invisible(NULL))
  }

  vsd <- vst(dds, blind = TRUE)
  mat <- assay(vsd)[selected_ids, , drop = FALSE]
  mat_z <- t(scale(t(mat)))
  mat_z[is.na(mat_z)] <- 0

  gene_labels <- count_gene_annot$gene_symbol[match(rownames(mat_z), count_gene_annot$gene_id)]
  gene_labels[is.na(gene_labels) | gene_labels == ""] <- rownames(mat_z)[is.na(gene_labels) | gene_labels == ""]
  rownames(mat_z) <- make.unique(gene_labels)

  meta <- as.data.frame(colData(dds)) %>%
    rownames_to_column("sample_id") %>%
    arrange(group2)
  mat_z <- mat_z[, meta$sample_id, drop = FALSE]

  ht <- Heatmap(
    mat_z,
    name = "VST\nz-score",
    col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
    top_annotation = HeatmapAnnotation(
      Group = meta$group2,
      col = list(Group = group_cols)
    ),
    column_split = meta$group2,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 6),
    column_names_gp = gpar(fontsize = 8),
    column_title = paste(cell_type, contrast_name)
  )

  save_heatmap_pdf(ht, paste0("heatmap_top_DEGs_", cell_type, "_", contrast_name), width = 8, height = 8)
}

run_contrasts <- function(dds, cell_type) {
  all_tables <- list()
  deg_summary <- list()

  for (contrast_name in names(contrast_specs)) {
    res <- results(dds, contrast = contrast_specs[[contrast_name]])
    res_tbl <- result_to_table(res, contrast_name)
    all_tables[[contrast_name]] <- res_tbl

    save_rds(res, file.path(object_dir, paste0("res_", cell_type, "_", contrast_name, ".rds")))
    save_csv(res_tbl, file.path(table_dir, paste0("DESeq2_", cell_type, "_", contrast_name, ".csv")))

    deg_counts <- res_tbl %>%
      count(status, name = "n") %>%
      complete(status = c("NS", "Down", "Up"), fill = list(n = 0)) %>%
      mutate(cell_type = cell_type, contrast = contrast_name)

    deg_summary[[contrast_name]] <- deg_counts
    save_csv(deg_counts, file.path(table_dir, paste0("DEG_counts_", cell_type, "_", contrast_name, ".csv")))

    save_plot(make_volcano(res_tbl, cell_type, contrast_name),
              paste0("volcano_", cell_type, "_", contrast_name), width = 7, height = 5.5)
    save_plot(make_deg_barplot(deg_counts, cell_type, contrast_name),
              paste0("DEG_barplot_", cell_type, "_", contrast_name), width = 5, height = 4.5)
    make_deg_heatmap(dds, res_tbl, cell_type, contrast_name)
  }

  list(results = all_tables, deg_summary = bind_rows(deg_summary))
}

hpmc_results <- run_contrasts(dds_hpmc, "HPMC")
hmec1_results <- run_contrasts(dds_hmec1, "HMEC1")

deg_summary <- bind_rows(hpmc_results$deg_summary, hmec1_results$deg_summary) %>%
  select(cell_type, contrast, status, n) %>%
  arrange(cell_type, contrast, factor(status, levels = c("Up", "Down", "NS")))

save_csv(deg_summary, file.path(table_dir, "DEG_counts_all_contrasts.csv"))

# ---- Focused target gene analysis ------------------------------------------

normalized_counts <- bind_rows(
  as.data.frame(counts(dds_hpmc, normalized = TRUE)) %>% rownames_to_column("gene_id") %>% mutate(cell_type_object = "HPMC"),
  as.data.frame(counts(dds_hmec1, normalized = TRUE)) %>% rownames_to_column("gene_id") %>% mutate(cell_type_object = "HMEC1")
) %>%
  filter(gene_id %in% target_gene_ids$gene_id) %>%
  pivot_longer(
    cols = matches("_quant$"),
    names_to = "sample",
    values_to = "normalized_count"
  ) %>%
  left_join(samples %>% select(sample, group1, group2, group3), by = "sample") %>%
  left_join(target_gene_ids, by = "gene_id") %>%
  filter(cell_type_object == as.character(group1)) %>%
  mutate(log2_normalized_count = log2(normalized_count + 1))

save_csv(normalized_counts, file.path(table_dir, "focused_target_gene_normalized_counts.csv"))

target_result_table <- bind_rows(
  bind_rows(hpmc_results$results) %>% mutate(cell_type = "HPMC"),
  bind_rows(hmec1_results$results) %>% mutate(cell_type = "HMEC1")
) %>%
  filter(gene_symbol %in% target_genes) %>%
  select(cell_type, contrast, gene_id, gene_symbol, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj, status)

save_csv(target_result_table, file.path(table_dir, "focused_target_gene_DESeq2_results.csv"))

if (nrow(normalized_counts) > 0) {
  target_expr_plot <- ggplot(
    normalized_counts,
    aes(group2, log2_normalized_count, color = group2)
  ) +
    geom_point(position = position_jitter(width = 0.08, height = 0), size = 2, alpha = 0.9) +
    stat_summary(fun = median, geom = "crossbar", width = 0.5, color = "black") +
    facet_grid(gene_symbol ~ group1, scales = "free_y") +
    scale_color_manual(values = group_cols) +
    labs(x = NULL, y = "log2 normalized count + 1", color = "Group",
         title = "Focused ExpandPD target genes") +
    theme_test(base_size = 11) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))

  save_plot(target_expr_plot, "focused_target_gene_expression", width = 10, height = 12)
}

# ---- ssGSEA Hallmark heatmaps ----------------------------------------------

highlight_hallmarks <- c(
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_ANGIOGENESIS",
  "HALLMARK_HYPOXIA",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_COMPLEMENT",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE"
)

hallmark_list_clean <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  transmute(gs_name, ensembl_clean = ensembl_gene) %>%
  distinct() %>%
  split(.$gs_name) %>%
  lapply(function(x) unique(x$ensembl_clean))

make_ssgsea <- function(dds, scope_name, split_by_cell = FALSE) {
  vsd <- vst(dds, blind = TRUE)
  expr <- assay(vsd)
  rownames(expr) <- sub("\\..*$", "", rownames(expr))
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]

  gene_sets <- lapply(hallmark_list_clean, function(ids) intersect(ids, rownames(expr)))
  gene_sets <- gene_sets[lengths(gene_sets) >= 10]
  gene_sets <- gene_sets[intersect(highlight_hallmarks, names(gene_sets))]

  param <- ssgseaParam(exprData = expr, geneSets = gene_sets, normalize = TRUE)
  scores <- gsva(param)
  scores_z <- t(scale(t(scores)))
  scores_z[is.na(scores_z)] <- 0

  score_tbl <- as.data.frame(scores) %>%
    rownames_to_column("hallmark") %>%
    pivot_longer(-hallmark, names_to = "sample", values_to = "ssgsea_score") %>%
    left_join(as.data.frame(colData(dds)) %>% rownames_to_column("sample_id"),
              by = c("sample" = "sample_id"))

  save_csv(score_tbl, file.path(table_dir, paste0("ssGSEA_Hallmark_scores_", scope_name, ".csv")))
  save_rds(scores, file.path(object_dir, paste0("ssGSEA_Hallmark_scores_", scope_name, ".rds")))

  meta <- as.data.frame(colData(dds)) %>%
    rownames_to_column("sample_id") %>%
    arrange(group1, group2)
  scores_z <- scores_z[, meta$sample_id, drop = FALSE]

  annotations <- list(Group = group_cols)
  top_annot <- HeatmapAnnotation(
    Group = meta$group2,
    col = annotations
  )
  split_value <- meta$group2

  if (split_by_cell) {
    top_annot <- HeatmapAnnotation(
      Cell_type = meta$group1,
      Group = meta$group2,
      col = list(Cell_type = cell_cols, Group = group_cols)
    )
    split_value <- interaction(meta$group1, meta$group2, drop = TRUE)
  }

  ht <- Heatmap(
    scores_z,
    name = "ssGSEA\nz-score",
    col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
    top_annotation = top_annot,
    column_split = split_value,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_column_names = TRUE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 8),
    column_names_gp = gpar(fontsize = 7),
    column_title = paste("Highlighted Hallmark pathways:", scope_name)
  )

  save_heatmap_pdf(ht, paste0("ssGSEA_Hallmark_heatmap_", scope_name), width = 10, height = 6)
}

make_ssgsea(dds_all, "all_retained_samples", split_by_cell = TRUE)
make_ssgsea(dds_hpmc, "HPMC", split_by_cell = FALSE)
make_ssgsea(dds_hmec1, "HMEC1", split_by_cell = FALSE)

# ---- Final console report ---------------------------------------------------

cat("\nFINAL SAMPLE TABLE\n")
print(samples %>% select(sample, group1, group2, group3, group4), n = Inf)

cat("\nSAMPLES PER CELL TYPE AND GROUP\n")
print(observed_cell_group)

cat("\nDEG COUNTS PER CONTRAST\n")
print(deg_summary, n = Inf)

cat("\nGENERATED OBJECTS\n")
cat(paste(generated_objects, collapse = "\n"), "\n")

cat("\nGENERATED PLOTS\n")
cat(paste(generated_plots, collapse = "\n"), "\n")

cat("\nGENERATED TABLES\n")
cat(paste(generated_tables, collapse = "\n"), "\n")
