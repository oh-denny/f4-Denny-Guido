
library(ComplexHeatmap)

# = HPMC =================

dds_hpmc
samples_hpmc

vsd_hpmc <- vst(dds_hpmc)
mat_hpmc <- assay(vsd_hpmc)

pca_hpmc <- prcomp(t(mat_hpmc))
top_hpmc <- unique(c(
  names(sort(abs(pca_hpmc$rotation[,1]), decreasing = TRUE))[1:1000],
  names(sort(abs(pca_hpmc$rotation[,2]), decreasing = TRUE))[1:1000]
))


colnames(samples_hpmc)[3] = "Groups"

samples_hpmc$Groups <- factor(samples_hpmc$Groups,
  levels = c("Control", "ShortTermPD", "LongTermPD"))

ord <- order(samples_hmec1$Groups)
samples_hpmc <- samples_hpmc[ord, ]
mat_hpmc <- mat_hpmc[, ord]

group_cols <- c("Control"     = "darkgreen",
                "ShortTermPD" = "darkblue",
                "LongTermPD"  = "darkred")

Heatmap(
  t(scale(t(mat_hpmc[top_hpmc, ]))),
  name = "z-score",
  top_annotation = HeatmapAnnotation(
    Groups = samples_hpmc$Groups,
    col = list(Groups = group_cols),
    annotation_legend_param = list(
      Groups = list(at = c("Control", "ShortTermPD", "LongTermPD")))),
  show_row_names = FALSE,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  column_split = samples_hpmc$Groups,
  row_names_gp = grid::gpar(fontsize = 6),
  column_names_gp = grid::gpar(fontsize = 8)
)

# = HMEC1 ================

dds_hmec1
samples_hpmc

vsd_hmec1 <- vst(dds_hmec1)
mat_hmec1 <- assay(vsd_hmec1)

pca_hmec1 <- prcomp(t(mat_hmec1))
top_hmec1 <- unique(c(
  names(sort(abs(pca_hmec1$rotation[,1]), decreasing = TRUE))[1:1000],
  names(sort(abs(pca_hmec1$rotation[,2]), decreasing = TRUE))[1:1000]
))

colnames(samples_hpmc)[3] = "Groups"

samples_hpmc$Groups <- factor(samples_hpmc$Groups,
  levels = c("Control", "ShortTermPD", "LongTermPD"))

ord <- order(samples_hpmc$Groups)
samples_hpmc <- samples_hpmc[ord, ]
mat_hmec1 <- mat_hmec1[, ord]

group_cols <- c("Control"     = "darkgreen",
                "ShortTermPD" = "darkblue",
                "LongTermPD"  = "darkred")

Heatmap(
  t(scale(t(mat_hmec1[top_hmec1, ]))),
  name = "z-score",
  top_annotation = HeatmapAnnotation(
    Groups = samples_hpmc$Groups,
    col = list(Groups = group_cols),
    annotation_legend_param = list(
      Groups = list(at = c("Control", "ShortTermPD", "LongTermPD")))),
  show_row_names = FALSE,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  column_split = samples_hpmc$Groups,
  row_names_gp = grid::gpar(fontsize = 6),
  column_names_gp = grid::gpar(fontsize = 8)
)




