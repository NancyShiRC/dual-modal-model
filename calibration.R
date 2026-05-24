try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE)
try(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"), silent = TRUE)

library(readxl)
library(pROC)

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
input_file <- file.path(data_dir, "model_output.xlsx")
output_dir <- file.path(project_dir, "outputs", "calibration")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
library(readxl)
library(tidyverse)
library(ggplot2)

# 1. 读取数据
data <- build_analysis_dataset(project_dir)

# 2. 定义模型信息
model_info <- tibble(
  model_name = c("Clinical", "HE", "Ki-67", "HE + Ki-67"),
  prob_col = c("Clinical", "HE", "IHC", "uniHEIHC"),
  color = c("#E69F00", "#5e65e6", "#418e8d", "#fc0000")
)

calculate_calibration_summary <- function(data, model_info, hl_groups = 10) {
  data %>%
    pivot_longer(
      cols = all_of(model_info$prob_col),
      names_to = "model",
      values_to = "pred_prob"
    ) %>%
    left_join(model_info, by = c("model" = "prob_col")) %>%
    group_by(group, model_name) %>%
    group_modify(~ {
      model_data <- .x %>%
        filter(!is.na(pred_prob), !is.na(ER_true_label)) %>%
        mutate(hl_bin = ntile(pred_prob, hl_groups))
      
      hl_data <- model_data %>%
        group_by(hl_bin) %>%
        summarise(
          observed_events = sum(ER_true_label),
          expected_events = sum(pred_prob),
          observed_nonevents = sum(1 - ER_true_label),
          expected_nonevents = sum(1 - pred_prob),
          .groups = "drop"
        )
      
      hl_statistic <- sum(
        if_else(
          hl_data$expected_events > 0,
          (hl_data$observed_events - hl_data$expected_events)^2 / hl_data$expected_events,
          0
        ),
        if_else(
          hl_data$expected_nonevents > 0,
          (hl_data$observed_nonevents - hl_data$expected_nonevents)^2 / hl_data$expected_nonevents,
          0
        )
      )
      hl_df <- n_distinct(hl_data$hl_bin) - 2
      hl_p_value <- if_else(hl_df > 0, pchisq(hl_statistic, df = hl_df, lower.tail = FALSE), NA_real_)
      
      tibble(
        n = nrow(model_data),
        events = sum(model_data$ER_true_label),
        hl_groups = n_distinct(hl_data$hl_bin),
        hl_statistic = hl_statistic,
        hl_df = hl_df,
        hl_p_value = hl_p_value,
        brier_score = mean((model_data$pred_prob - model_data$ER_true_label)^2)
      )
    }) %>%
    ungroup()
}

# 3. 校准曲线生成函数
generate_calibration_plot <- function(group_type) {
  # 数据过滤与处理
  plot_data <- data %>%
    filter(group == group_type) %>%
    pivot_longer(
      cols = all_of(model_info$prob_col),
      names_to = "model",
      values_to = "pred_prob"
    ) %>%
    left_join(model_info, by = c("model" = "prob_col")) %>%
    mutate(
      pred_bin = cut(pred_prob, 
                     breaks = seq(0, 1, 0.33),
                     include.lowest = TRUE)
    ) %>%
    group_by(model_name, pred_bin) %>%
    summarise(
      mean_pred = mean(pred_prob),
      mean_obs = mean(ER_true_label),
      color = first(color),
      .groups = "drop"
    )
  
  # 设置图例顺序
  legend_order <- c("Perfectly Calibrated","Clinical", "HE", "Ki-67",
                    "HE + Ki-67")
  plot_data$model_name <- factor(plot_data$model_name, levels = legend_order)
   
  # 可视化
  ggplot(plot_data, aes(x = mean_pred, y = mean_obs)) +
    geom_abline(intercept = 0, slope = 1, 
                linetype = "dashed", color = "grey60") +
    geom_line(aes(color = model_name), linewidth = 2) +
    # geom_point(aes(color = model_name), size = 0.8, alpha = 0.8) +  # 固定点大小
    scale_color_manual(
      values = setNames(model_info$color, model_info$model_name),
      guide = guide_legend(
        title = "Models",
        ncol = 1,  # 单列图例
        keywidth = unit(2, "cm"),
        title.position = "top",
        override.aes = list(size = 5))
    ) +
    labs(
      x = "Predicted Probability",
      y = "Observed Probability",
      title = paste(str_to_title(group_type), "Cohort")
    ) +
    coord_fixed(ratio = 1) +
    xlim(0, 1) + ylim(0, 1) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 24),
      legend.position = c(0.98, 0.02),  # 调整右下角位置
      legend.justification = c(1, 0),
      legend.background = element_rect(fill = "white", colour = "grey50"),
      legend.box.background = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      legend.spacing.y = unit(0.2, "cm"),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.5),
      axis.title.x = element_text(size = 18),  # 设置x轴标题字号
      axis.title.y = element_text(size = 18),  # 设置y轴标题字号
      axis.text.x = element_text(size = 16),   # 设置x轴刻度字号
      axis.text.y = element_text(size = 16),    # 设置y轴刻度字号
      legend.title = element_text(size = 16),  # 图注标题字号
      legend.text = element_text(size = 14)   # 图注项字号
    )
}

# 4. 生成并保存所有分组图形
# 训练组
train_plot <- generate_calibration_plot("Train")
#print(train_plot)
# 内部验证组
internal_plot <- generate_calibration_plot("Internal Validation")
#print(internal_plot)
# 外部验证组
external_plot <- generate_calibration_plot("External Validation")
#print(external_plot)

ggsave("train.pdf", train_plot, width = 10, height = 8, dpi = 600)
ggsave("internal.pdf", internal_plot, width = 10, height = 8, dpi = 600)
ggsave("external.pdf", external_plot, width = 10, height = 8, dpi = 600)

calibration_summary <- calculate_calibration_summary(data, model_info)
write_csv(calibration_summary, "calibration_summary.csv")
