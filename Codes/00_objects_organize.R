
library(tidyverse)

# = Saving ============

# saveRDS("./Objects/samples.rds") 
# saveRDS("./Objects/counts_df.rds")
# saveRDS(dds_hpmc, "./Objects/dds_hpmc.rds")
# saveRDS(res_STvsCtr_hpmc, "./Objects/res_STvsCtr_hpmc.rds")
# saveRDS(res_LTvsCtr_hpmc, "./Objects/res_LTvsCtr_hpmc.rds")

# saveRDS(dds_hmec1, "./Objects/dds_hmec1.rds")
# saveRDS(res_STvsCtr_hmec1, "./Objects/res_STvsCtr_hmec1.rds")
# saveRDS(res_LTvsCtr_hmec1, "./Objects/res_LTvsCtr_hmec1.rds")

# = Reading ===========

samples = readRDS("./Objects/samples.rds") 
counts_df = readRDS("./Objects/counts_df.rds")
samples_hpmc = samples %>% filter(group1 == "HPMC")
counts_hpmc = counts_df[,colnames(counts_df) %in% unique(samples_hpmc$sample)]

dds_hpmc = readRDS("./Objects/dds_hpmc.rds")
res_STvsCtr_hpmc = readRDS("./Objects/res_STvsCtr_hpmc.rds")
res_LTvsCtr_hpmc = readRDS("./Objects/res_LTvsCtr_hpmc.rds")

dds_hmec1 = readRDS("./Objects/dds_hmec1.rds")
res_STvsCtr_hmec1 = readRDS("./Objects/res_STvsCtr_hmec1.rds")
res_LTvsCtr_hmec1 = readRDS("./Objects/res_LTvsCtr_hmec1.rds")


