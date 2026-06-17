
# Main reference: https://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html

# = HPMC ===============================================================================================

library(tidyverse)
library(DESeq2)

samples = readRDS("./Objects/samples.rds") 
counts_df = readRDS("./Objects/counts_df.rds")

# head(samples)
# head(counts_df)

samples_hpmc = samples %>% filter(group1 == "HPMC")
counts_hpmc = counts_df[,colnames(counts_df) %in% unique(samples_hpmc$sample)]

# head(samples_hpmc)
# head(counts_hpmc)
# dim(counts_hpmc)

samples_hpmc$group2 = factor(samples_hpmc$group2, levels = c("Control", "ShortTermPD", "LongTermPD"))
dds_hpmc <- DESeqDataSetFromMatrix(countData = as.matrix(round(counts_hpmc)),
                              colData = samples_hpmc,
                              design= ~group2)
dds_hpmc <- DESeq(dds_hpmc)

smallestGroupSize <- 3
keep <- rowSums(counts(dds_hpmc) >= 10) >= smallestGroupSize
dds_hpmc <- dds_hpmc[keep,]

resultsNames(dds_hpmc)
# res_STvsCtr_hpmc <- results(dds_hpmc, name="group2_ShortTermPD_vs_Control")
# res_LTvsCtr_hpmc <- results(dds_hpmc, name="group2_LongTermPD_vs_Control")

res_STvsCtr_hpmc <- lfcShrink(dds_hpmc, coef="group2_ShortTermPD_vs_Control", type="normal")
res_LTvsCtr_hpmc <- lfcShrink(dds_hpmc, coef="group2_LongTermPD_vs_Control", type="normal")

# = HMEC1 ==============================================================================================

library(tidyverse)
library(DESeq2)

samples = readRDS("./Objects/samples.rds") 
counts_df = readRDS("./Objects/counts_df.rds")

# head(samples)
# head(counts_df)

samples_hmec1 = samples %>% filter(group1 == "HMEC1")
counts_hmec1 = counts_df[,colnames(counts_df) %in% unique(samples_hmec1$sample)]

# head(samples_hmec1)
# head(counts_hmec1)
# dim(counts_hmec1)

samples_hmec1$group2 = factor(samples_hmec1$group2, levels = c("Control", "ShortTermPD", "LongTermPD"))
dds_hmec1 <- DESeqDataSetFromMatrix(countData = as.matrix(round(counts_hmec1)),
                              colData = samples_hmec1,
                              design= ~group2)
dds_hmec1 <- DESeq(dds_hmec1)

smallestGroupSize <- 3
keep <- rowSums(counts(dds_hmec1) >= 10) >= smallestGroupSize
dds_hmec1 <- dds_hmec1[keep,]

resultsNames(dds_hmec1)
# res_STvsCtr_hmec1 <- results(dds_hmec1, name = "group2_ShortTermPD_vs_Control")
# res_LTvsCtr_hmec1 <- results(dds_hmec1, name = "group2_LongTermPD_vs_Control")

res_STvsCtr_hmec1 <- lfcShrink(dds_hmec1, coef="group2_ShortTermPD_vs_Control", type="normal")
res_LTvsCtr_hmec1 <- lfcShrink(dds_hmec1, coef="group2_LongTermPD_vs_Control", type="normal")


