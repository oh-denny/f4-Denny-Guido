
# = References ==================================================
# Tx2import reference: https://www.bioconductor.org/packages//release/bioc/vignettes/tximport/inst/doc/tximport.html
# Heatmap main reference: https://jokergoo.github.io/ComplexHeatmap-reference/book/

# = Mapping rate ================================================

log_files = list.files("./Objects/quants/", pattern = "log", full.names = TRUE, recursive = TRUE)

mapping_data <- lapply(log_files, function(file) {
  lines <- readLines(file, warn = FALSE)
  rate_line <- grep("Mapping rate =", lines, value = TRUE)
  if (length(rate_line) > 0) {
    rate <- sub(".*Mapping rate = ([0-9.]+%)", "\\1", rate_line[1])
  } else {
    rate <- NA
  }
  data.frame(file = file, mapping_rate = rate, stringsAsFactors = FALSE)
})

mapping_df <- do.call(rbind, mapping_data)

# = Lecture =====================================================

library(readr)

files = list.files("./Objects/quants/", pattern = ".sf", full.names = TRUE, recursive = TRUE)

library(readxl)

samples = read_xlsx("./Objects/metadata.xlsx", sheet = "Sheet1")
 
samples$quants = files
names(files) = paste0(samples$quants)
all(file.exists(files)) # Se aparecer FALSE tem algo errado, averiguar!

library(rtracklayer)

# gtf <- import("./Objects/gencode.v49.annotation.gtf")
# tx <- gtf[gtf$type == "transcript"]
# tx2gene <- data.frame(
#   transcript_id = tx$transcript_id,
#   gene_id = tx$gene_id,
#   gene_name = tx$gene_name
# )

# saveRDS(tx2gene, "./Objects/tx2gene.rds")
tx2gene = readRDS("./Objects/tx2gene.rds")

colnames(tx2gene) = c("transcript", "gene_name")

library(tximport)

txi = tximport(files,
                  type = "salmon",
                  tx2gene = tx2gene,
                  ignoreAfterBar = TRUE)

names(txi)
tail(txi$counts)

library(tidyverse)
counts_df = txi$counts %>% as.data.frame()
colnames(counts_df) <- basename(dirname(colnames(counts_df)))
head(counts_df)
dim(counts_df)

# saveRDS(counts_df, "./Objects/counts_df.rds")
counts_df = readRDS("./Objects/counts_df.rds")

# = Screening heatmap ===========================================

library(dplyr)
library(matrixStats)
library(ComplexHeatmap)
library(circlize)

samples
counts_df

samples <- samples %>%
  mutate(sample = basename(dirname(quants))) %>%
  filter(sample %in% colnames(counts_df)) %>%
  arrange(match(sample, colnames(counts_df)))

# saveRDS(samples, "./Objects/samples.rds")
samples = readRDS("./Objects/samples.rds")

meta <- samples %>%
  select(group1, group2, group3, group4)

rownames(meta) <- samples$sample

mat <- as.matrix(counts_df)

mat <- log2(mat + 1)

vars <- rowVars(mat)
top_genes <- names(sort(vars, decreasing = TRUE))[1:1000]

mat_top <- mat[top_genes, ]

mat_z <- t(scale(t(mat_top)))
mat_z[is.na(mat_z)] <- 0

ann_colors <- list(
  group1 = structure(
    circlize::rand_color(length(unique(meta$group1))),
    names = unique(meta$group1)
  ),
  group2 = structure(
    circlize::rand_color(length(unique(meta$group2))),
    names = unique(meta$group2)
  ),
  group3 = structure(
    circlize::rand_color(length(unique(meta$group3))),
    names = unique(meta$group3)
  ),
  group4 = structure(
    circlize::rand_color(length(unique(meta$group4))),
    names = unique(meta$group4)
  )
)

ha <- HeatmapAnnotation(
  df = meta,
  col = ann_colors,
  annotation_name_side = "left",
  simple_anno_size = unit(4, "mm")
)

ht <- Heatmap(
  mat_z,
  name = "Z-score",
  top_annotation = ha,
  col = colorRamp2(
    c(-2, 0, 2),
    c("#2166AC", "white", "#B2182B")
  ),
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = FALSE,
  show_column_names = TRUE,
  column_names_rot = 45,
  row_title = "Top 1000 most variable genes",
  column_title = "Samples",
  row_dend_width = unit(2, "cm"),
  column_dend_height = unit(2, "cm"),
  use_raster = TRUE
)

library(httpgd)
hgd()
draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)





