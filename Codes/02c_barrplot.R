
library(ggplot2)
library(tidyverse)
library(httpgd)
hgd()

# = HPMC =========

res_STvsCtr_hpmc
res_LTvsCtr_hpmc

res_STvsCtr_hpmc2 = res_STvsCtr_hpmc %>%
    as.data.frame() %>%
    mutate(status = case_when(
        pvalue < 0.05 & log2FoldChange < 0 ~ "Down",
        pvalue < 0.05 & log2FoldChange > 0 ~ "Up",
        TRUE ~ "NS"
        )) %>%
    dplyr::count(status) %>%
    mutate(status = factor(status, levels = c("NS", "Down", "Up")))
  
ggplot(res_STvsCtr_hpmc2 %>% filter(status != "NS"), aes(x = status, y = n, fill = status)) +
  geom_col(alpha = 0.7, width = 0.7) +
  scale_fill_manual(values = c("NS" = "grey75", "Down" = "blue", "Up"   = "red")) +
  theme_test(14) +
  labs(x = NULL, y = "Gene count", fill = NULL) + 
  geom_text(aes(label = n), vjust = -0.3)

res_LTvsCtr_hpmc2 = res_LTvsCtr_hpmc %>%
    as.data.frame() %>%
    mutate(status = case_when(
        pvalue < 0.05 & log2FoldChange < 0 ~ "Down",
        pvalue < 0.05 & log2FoldChange > 0 ~ "Up",
        TRUE ~ "NS"
        )) %>%
    dplyr::count(status) %>%
    mutate(status = factor(status, levels = c("NS", "Down", "Up")))
  
ggplot(res_LTvsCtr_hpmc2 %>% filter(status != "NS"), aes(x = status, y = n, fill = status)) +
  geom_col(alpha = 0.7, width = 0.7) +
  scale_fill_manual(values = c("NS" = "grey75", "Down" = "blue", "Up"   = "red")) +
  theme_test(14) +
  labs(x = NULL, y = "Gene count", fill = NULL) + 
  geom_text(aes(label = n), vjust = -0.3)

# = HMEC1 =========

res_STvsCtr_hmec1
res_LTvsCtr_hmec1

res_STvsCtr_hmec1_2 = res_STvsCtr_hmec1 %>%
    as.data.frame() %>%
    mutate(status = case_when(
        pvalue < 0.05 & log2FoldChange < 0 ~ "Down",
        pvalue < 0.05 & log2FoldChange > 0 ~ "Up",
        TRUE ~ "NS"
        )) %>%
    dplyr::count(status) %>%
    mutate(status = factor(status, levels = c("NS", "Down", "Up")))
  
ggplot(res_STvsCtr_hmec1_2 %>% filter(status != "NS"), aes(x = status, y = n, fill = status)) +
  geom_col(alpha = 0.7, width = 0.7) +
  scale_fill_manual(values = c("NS" = "grey75", "Down" = "blue", "Up"   = "red")) +
  theme_test(14) +
  labs(x = NULL, y = "Gene count", fill = NULL) + 
  geom_text(aes(label = n), vjust = -0.3)

res_LTvsCtr_hmec1_2 = res_LTvsCtr_hmec1 %>%
    as.data.frame() %>%
    mutate(status = case_when(
        pvalue < 0.05 & log2FoldChange < 0 ~ "Down",
        pvalue < 0.05 & log2FoldChange > 0 ~ "Up",
        TRUE ~ "NS"
        )) %>%
    dplyr::count(status) %>%
    mutate(status = factor(status, levels = c("NS", "Down", "Up")))
  
ggplot(res_LTvsCtr_hmec1_2 %>% filter(status != "NS"), aes(x = status, y = n, fill = status)) +
  geom_col(alpha = 0.7, width = 0.7) +
  scale_fill_manual(values = c("NS" = "grey75", "Down" = "blue", "Up"   = "red")) +
  theme_test(14) +
  labs(x = NULL, y = "Gene count", fill = NULL) + 
  geom_text(aes(label = n), vjust = -0.3)


