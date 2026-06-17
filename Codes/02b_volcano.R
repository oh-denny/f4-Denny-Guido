
library(ggplot2)
library(tidyverse)
library(httpgd)
hgd()

# = HPMC =========

res_STvsCtr_hpmc
res_LTvsCtr_hpmc

ggplot(res_STvsCtr_hpmc, aes(log2FoldChange, -log10(pvalue))) +
  geom_point(aes(color = case_when(
    pvalue < 0.05 & log2FoldChange < -0 ~ "Down",
    pvalue < 0.05 & log2FoldChange >  0 ~ "Up",
    TRUE ~ "NS"
  )),
  alpha = .7, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey40") +
  geom_vline(xintercept = c(-0, 0), linetype = 2, color = "grey40") +
  scale_color_manual(values = c(
    "Down" = "blue",
    "NS"   = "grey75",
    "Up"   = "red"
  )) +
  theme_test() +
  labs(color = NULL)

ggplot(res_LTvsCtr_hpmc, aes(log2FoldChange, -log10(pvalue))) +
  geom_point(aes(color = case_when(
    pvalue < 0.05 & log2FoldChange < -0 ~ "Down",
    pvalue < 0.05 & log2FoldChange >  0 ~ "Up",
    TRUE ~ "NS"
  )),
  alpha = .7, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey40") +
  geom_vline(xintercept = c(-0, 0), linetype = 2, color = "grey40") +
  scale_color_manual(values = c(
    "Down" = "blue",
    "NS"   = "grey75",
    "Up"   = "red"
  )) +
  theme_test() +
  labs(color = NULL)

# = HMEC1 =========

res_STvsCtr_hmec1
res_LTvsCtr_hmec1

ggplot(res_STvsCtr_hmec1, aes(log2FoldChange, -log10(pvalue))) +
  geom_point(aes(color = case_when(
    pvalue < 0.05 & log2FoldChange < -0 ~ "Down",
    pvalue < 0.05 & log2FoldChange >  0 ~ "Up",
    TRUE ~ "NS"
  )),
  alpha = .7, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey40") +
  geom_vline(xintercept = c(-0, 0), linetype = 2, color = "grey40") +
  scale_color_manual(values = c(
    "Down" = "blue",
    "NS"   = "grey75",
    "Up"   = "red"
  )) +
  theme_test() +
  labs(color = NULL)

ggplot(res_LTvsCtr_hmec1, aes(log2FoldChange, -log10(pvalue))) +
  geom_point(aes(color = case_when(
    pvalue < 0.05 & log2FoldChange < -0 ~ "Down",
    pvalue < 0.05 & log2FoldChange >  0 ~ "Up",
    TRUE ~ "NS"
  )),
  alpha = .7, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey40") +
  geom_vline(xintercept = c(-0, 0), linetype = 2, color = "grey40") +
  scale_color_manual(values = c(
    "Down" = "blue",
    "NS"   = "grey75",
    "Up"   = "red"
  )) +
  theme_test() +
  labs(color = NULL)

