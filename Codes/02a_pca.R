
library(DESeq2)
library(ggplot2)
library(httpgd)
hgd()

# = HPMC =================

dds_hpmc

library(DESeq2)
library(ggplot2)
library(gridExtra)

vsd_hpmc <- vst(dds_hpmc)
mat_hpmc <- assay(vsd_hpmc)

gene_var_hpmc <- apply(mat_hpmc, 1, var)
mat_hpmc_top <- mat_hpmc[rownames(mat_hpmc), , drop = FALSE]

pca_res_hpmc <- prcomp(t(mat_hpmc_top), scale. = TRUE)
pca_df_hpmc <- as.data.frame(pca_res_hpmc$x)
pca_df_hpmc$Group <- colData(vsd_hpmc)$group2
order <- factor(c("Control", "ShortTermPD", "LongTermPD"))
pca_df_hpmc$Group <- factor(pca_df_hpmc$Group, levels = order)

extended_palette <- colorRampPalette(c("darkgreen", "darkblue", "darkred"))(length(order))
names(extended_palette) <- order

explained_var_hpmc <- (pca_res_hpmc$sdev^2) / sum(pca_res_hpmc$sdev^2) * 100

p1 = ggplot(as.data.frame(pca_df_hpmc), aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = extended_palette, name = "Groups") +
  xlab(paste0("PC1 (", round(explained_var_hpmc[1], 1), "%)")) +
  ylab(paste0("PC2 (", round(explained_var_hpmc[2], 1), "%)")) +
  theme_test(base_size = 14) +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14),
        legend.position = "bottom")

p2 = ggplot(as.data.frame(pca_df_hpmc), aes(x = PC1, y = PC3, color = Group)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = extended_palette, name = "Groups") +
  xlab(paste0("PC1 (", round(explained_var_hpmc[1], 1), "%)")) +
  ylab(paste0("PC3 (", round(explained_var_hpmc[3], 1), "%)")) +
  theme_test(base_size = 14) +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14),
        legend.position = "bottom")
p3 = ggplot(as.data.frame(pca_df_hpmc), aes(x = PC2, y = PC3, color = Group)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = extended_palette, name = "Groups") +
  xlab(paste0("PC2 (", round(explained_var_hpmc[2], 1), "%)")) +
  ylab(paste0("PC3 (", round(explained_var_hpmc[3], 1), "%)")) +
  theme_test(base_size = 14) +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14),
        legend.position = "bottom")

eigen_df_hpmc <- data.frame(
  PC = paste0("PC", 1:8),
  Variance = explained_var_hpmc[1:8]
)

eigen_df_hpmc$PC <- factor(eigen_df_hpmc$PC, levels = paste0("PC", 1:8))

p0 = ggplot(eigen_df_hpmc, aes(x = PC, y = Variance, fill = PC)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = paste0(round(Variance, 1), "%")),
            vjust = -0.5, size = 3.5) +
  scale_fill_brewer(palette = "Pastel1", name = "PCs") +
  ylab("Explained Variance (%)") +
  xlab("Principal Components") +
  theme_test(base_size = 14) +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14),
        legend.position = "bottom")

library(patchwork)

combined_plot_hpmc <- p0 + p1 + p2 + p3 + 
  plot_layout(guides = "collect") & 
  theme(legend.position = "right")   
print(combined_plot_hpmc)

# = HMEC1 ================

dds_hmec1

library(DESeq2)
library(ggplot2)
library(gridExtra)

vsd_hmec1 <- vst(dds_hmec1)
mat_hmec1 <- assay(vsd_hmec1)

gene_var_hmec1 <- apply(mat_hmec1, 1, var)
mat_hmec1_top <- mat_hmec1[rownames(mat_hmec1), , drop = FALSE]

pca_res_hmec1 <- prcomp(t(mat_hmec1_top), scale. = TRUE)
pca_df_hmec1 <- as.data.frame(pca_res_hmec1$x)
pca_df_hmec1$Group <- colData(vsd_hmec1)$group2
order <- factor(c("Control", "ShortTermPD", "LongTermPD"))
pca_df_hmec1$Group <- factor(pca_df_hmec1$Group, levels = order)

extended_palette <- colorRampPalette(c("darkgreen", "darkblue", "darkred"))(length(order))
names(extended_palette) <- order

explained_var_hmec1 <- (pca_res_hmec1$sdev^2) / sum(pca_res_hmec1$sdev^2) * 100

p1 = ggplot(as.data.frame(pca_df_hmec1), aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = extended_palette, name = "Groups") +
  xlab(paste0("PC1 (", round(explained_var_hmec1[1], 1), "%)")) +
  ylab(paste0("PC2 (", round(explained_var_hmec1[2], 1), "%)")) +
  theme_test(base_size = 14) +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14),
        legend.position = "bottom")

p2 = ggplot(as.data.frame(pca_df_hmec1), aes(x = PC1, y = PC3, color = Group)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = extended_palette, name = "Groups") +
  xlab(paste0("PC1 (", round(explained_var_hmec1[1], 1), "%)")) +
  ylab(paste0("PC3 (", round(explained_var_hmec1[3], 1), "%)")) +
  theme_test(base_size = 14) +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14),
        legend.position = "bottom")
p3 = ggplot(as.data.frame(pca_df_hmec1), aes(x = PC2, y = PC3, color = Group)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = extended_palette, name = "Groups") +
  xlab(paste0("PC2 (", round(explained_var_hmec1[2], 1), "%)")) +
  ylab(paste0("PC3 (", round(explained_var_hmec1[3], 1), "%)")) +
  theme_test(base_size = 14) +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14),
        legend.position = "bottom")

eigen_df_hmec1 <- data.frame(
  PC = paste0("PC", 1:8),
  Variance = explained_var_hmec1[1:8]
)

eigen_df_hmec1$PC <- factor(eigen_df_hmec1$PC, levels = paste0("PC", 1:8))

p0 = ggplot(eigen_df_hmec1, aes(x = PC, y = Variance, fill = PC)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = paste0(round(Variance, 1), "%")),
            vjust = -0.5, size = 3.5) +
  scale_fill_brewer(palette = "Pastel1", name = "PCs") +
  ylab("Explained Variance (%)") +
  xlab("Principal Components") +
  theme_test(base_size = 14) +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14),
        legend.position = "bottom")

library(patchwork)

combined_plot_hmec1 <- p0 + p1 + p2 + p3 + 
  plot_layout(guides = "collect") & 
  theme(legend.position = "right")   
print(combined_plot_hmec1)

