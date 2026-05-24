try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE)
try(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"), silent = TRUE)

library(readxl)
library(tidyverse)
library(ggplot2)


get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  script_arg <- args[startsWith(args, file_arg)]
  if (length(script_arg) > 0) {
    return(dirname(normalizePath(sub(file_arg, "", script_arg[1]))))
  }
  getwd()
}

project_dir <- get_script_dir()
data_dir <- file.path(project_dir, "rawdata")

source(file.path(project_dir, "load_analysis_data.R"))
output_dir <- file.path(project_dir, "outputs", "oncoplot")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)


#基因瀑布图
library(maftools)
library(readxl)
library(dplyr)
library(tidyr)
# 读取MAF数据
maf_data <- read_excel(file.path(data_dir, "mafdata.xlsx"), sheet = 1)
uni_heihc_data <- build_analysis_dataset(project_dir) %>%
  transmute(
    ID = as.character(ID),
    uniHEIHC = as.numeric(uniHEIHC),
    UNI_HEIHC_label = factor(
      ifelse(as.integer(HEIHC_label) == 1, "High risk", "Low risk"),
      levels = c("High risk", "Low risk")
    )
  )

clinical_data <- read_excel(file.path(data_dir, "baseline.xlsx"), sheet = 1) %>%
  mutate(
    ID = as.character(ID),
    Tumor_Sample_Barcode = as.character(Tumor_Sample_Barcode),
    ER_true_label = factor(ER_true_label, levels = c("Present", "Absent"))
  ) %>%
  left_join(uni_heihc_data, by = "ID") %>%
  filter(Tumor_Sample_Barcode %in% unique(maf_data$Tumor_Sample_Barcode))

# 保存为MAF对象需要的TSV格式（临时文件）
write.table(maf_data, "temp_maf.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# 导入MAF数据
maf <- read.maf(
  maf = "temp_maf.tsv",
  clinicalData = clinical_data,
  verbose = FALSE
)
# 计算每个样本的突变条目数，用于组内排序；这不是按Mb标准化的TMB。
mutation_count_data <- maf@variants.per.sample
colnames(mutation_count_data) <- c("Tumor_Sample_Barcode", "Mutation_Count")

# 合并临床信息和突变条目数
clinical_mutation_count <- merge(
  maf@clinical.data,
  mutation_count_data,
  by = "Tumor_Sample_Barcode"
) %>%
  mutate(
    ER_true_label = factor(ER_true_label, levels = c("Present", "Absent")),
    UNI_HEIHC_label = factor(UNI_HEIHC_label, levels = c("High risk", "Low risk"))
  )

# 关键修改2：确保PDF视觉顺序：
# Present组在前、Absent组在后；每组内部按突变条目数/TMB由高到低排列。
sample_order_for_plot <- clinical_mutation_count %>%
  arrange(ER_true_label, desc(Mutation_Count)) %>%
  pull(Tumor_Sample_Barcode)

# 放大底部图例色块，但不改变图例文字大小。
legend_key_scale <- 1.5
legend_key_target_cex <- 1.5 * legend_key_scale
oncoplot_with_larger_legend_keys <- maftools::oncoplot
legend_env <- new.env(parent = environment(maftools::oncoplot))
legend_env$legend <- function(...) {
  args <- list(...)
  if (!is.null(args$pch)) {
    if (is.null(args$pt.cex)) {
      args$pt.cex <- if (!is.null(args$cex)) args$cex else 1
    }
    args$pt.cex <- args$pt.cex * legend_key_scale
    if (!is.null(args$title) && args$title %in% c("ER_true_label", "UNI_HEIHC_label")) {
      args$pt.cex <- legend_key_target_cex
    }
  }
  do.call(graphics::legend, args)
}
environment(oncoplot_with_larger_legend_keys) <- legend_env

pdf("oncoplot.pdf", width = 10, height = 8)
# 绘制oncoplot
oncoplot_with_larger_legend_keys(
  maf = maf,
  clinicalFeatures = c("ER_true_label", "UNI_HEIHC_label"),
  sortByAnnotation = FALSE,    # 使用sampleOrder精确控制分组与组内TMB顺序
  sampleOrder = sample_order_for_plot,  # 使用自定义样本顺序
  annotationColor = list(
    UNI_HEIHC_label = c("High risk" = "#2E9FDF", "Low risk" = "#ECC800"),
    ER_true_label = c("Absent" = "#E59436", "Present" = "#1D446C")
  ),
  top = 35,
  fontSize = 0.8,
  draw_titv = FALSE,
  legendFontSize = 1.5,
  annotationFontSize = 1.5
)
dev.off()
