library(readxl)
library(dplyr)
library(ggplot2)

try(Sys.setlocale("LC_ALL", "zh_CN.UTF-8"), silent = TRUE)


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
out_dir <- file.path(project_dir, "outputs", "sorted_bar_plot")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cutoff <- 0.5
risk_colors <- c("High risk" = "#2E9FDF", "Low risk" = "#ECC800")

dat_raw <- build_analysis_dataset(project_dir)

status_col <- if ("DFS_status" %in% names(dat_raw)) {
  "DFS_status"
} else if ("DFS_state" %in% names(dat_raw)) {
  "DFS_state"
} else {
  stop("Input data must contain DFS_status or DFS_state.")
}

plot_df <- dat_raw %>%
  mutate(
    DFS_time = as.numeric(DFS_time),
    DFS_status = as.integer(.data[[status_col]]),
    risk_score = as.numeric(uniHEIHC),
    risk_group = factor(
      # uniHEIHC model risk definition: predicted value >= 0.5 is High risk.
      ifelse(risk_score >= cutoff, "High risk", "Low risk"),
      levels = c("High risk", "Low risk")
    )
  ) %>%
  filter(
    DFS_status == 1,
    !is.na(DFS_time),
    !is.na(risk_group)
  ) %>%
  arrange(desc(DFS_time), desc(risk_group)) %>%
  mutate(
    patient_order = row_number(),
    patient_id_plot = factor(patient_order, levels = patient_order)
  )

write.csv(
  plot_df,
  file.path(out_dir, "sorted_DFS_event_patients_data.csv"),
  row.names = FALSE
)

y_max <- ceiling(max(plot_df$DFS_time, na.rm = TRUE) / 12) * 12

p <- ggplot(plot_df, aes(x = patient_id_plot, y = DFS_time, fill = risk_group)) +
  geom_hline(yintercept = 12, linetype = "dashed", color = "grey60", linewidth = 0.4) +
  geom_col(width = 0.72, color = NA) +
  scale_fill_manual(
    values = risk_colors,
    breaks = c("High risk", "Low risk"),
    name = NULL
  ) +
  scale_y_continuous(
    limits = c(0, y_max),
    breaks = seq(0, y_max, by = 12),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = "Patients",
    y = "DFS\n(months)"
  ) +
  theme_classic(base_family = "sans", base_size = 8) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_text(size = 8, color = "black"),
    axis.title.y = element_text(size = 8, color = "black", angle = 0, vjust = 0.5),
    axis.text.y = element_text(size = 7, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.45),
    axis.ticks.y = element_line(color = "black", linewidth = 0.4),
    legend.position = "inside",
    legend.position.inside = c(0.76, 0.86),
    legend.justification = c(0, 1),
    legend.background = element_blank(),
    legend.key.size = unit(0.26, "cm"),
    legend.text = element_text(size = 7, color = "black"),
    plot.margin = margin(8, 12, 8, 8)
  ) +
  guides(fill = guide_legend(override.aes = list(color = "black", linewidth = 0.4)))

ggsave(
  filename = file.path(out_dir, "sorted_DFS_bar_plot.pdf"),
  plot = p,
  width = 6.2,
  height = 3.2,
  units = "in",
  device = "pdf"
)

summary_df <- plot_df %>%
  count(risk_group, name = "n") %>%
  mutate(percent = round(n / sum(n) * 100, 1))

write.csv(
  summary_df,
  file.path(out_dir, "sorted_DFS_bar_plot_summary.csv"),
  row.names = FALSE
)

message("Saved outputs to: ", out_dir)
message("Risk grouping confirmed: High risk = uniHEIHC >= ", cutoff, "; Low risk = uniHEIHC < ", cutoff)
