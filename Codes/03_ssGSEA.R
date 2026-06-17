
library(DESeq2)
library(dplyr)
library(tibble)
library(msigdbr)
library(GSVA)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(stringr)

vsd <- vst(dds, blind = TRUE)

expr_vst <- assay(vsd)


hallmark_df <- msigdbr(
  species = "mouse",
  category = "H"
)

colnames(gene_annot)[2]="gene_symbol"
hallmark_df=left_join(hallmark_df, gene_annot, by="gene_symbol")


hallmark_list <- split(
  hallmark_df$ENSEMBL,
  hallmark_df$gs_name
)

hallmark_list <- lapply(hallmark_list, unique)

hallmark_list <- lapply(hallmark_list, function(g) {
  intersect(g, rownames(expr_vst))
})

hallmark_list <- hallmark_list[lengths(hallmark_list) >= 10]

param <- ssgseaParam(
  exprData = expr_vst,
  geneSets = hallmark_list,
  normalize = TRUE
)

ssgsea_scores <- gsva(param)

dim(ssgsea_scores)


ssgsea_z <- ssgsea_scores
ssgsea_z[is.na(ssgsea_z)] <- 0


ssgsea_z_top <- ssgsea_z


head(ssgsea_z_top)


meta_plot <- metaData %>%
  as.data.frame() %>%
  arrange(Group)


ha <- HeatmapAnnotation(
  Class = meta_plot$Group,
  col = list(
    Class = c(
      Uninfected = "grey75",
      L.donovani = "#A33A3A",
      L.infantum = "#333A73"
      )
  ),
  annotation_name_gp = gpar(fontsize = 10),
  simple_anno_size = unit(4, "mm")
)


col_fun <- colorRamp2(
  c(-2, 0, 2),
  c("#2166AC", "white", "#B2182B")
)

ht <- Heatmap(
  t(scale(t(ssgsea_z_top))),
  name = "ssGSEA\nz-score",
  col = col_fun,
  top_annotation = ha,
  column_split = meta_plot$Group,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 9),
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  border = TRUE
)

draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)


