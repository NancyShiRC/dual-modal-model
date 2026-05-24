library(readxl)
library(dplyr)
library(survival)
library(survminer)
library(ggplot2)
library(grid)
library(cowplot)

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
out_dir <- file.path(project_dir, "outputs", "KM_uniHEIHC_cohort_and_pooled_subgroup")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dat <- build_analysis_dataset(project_dir) %>%
  mutate(
    cohort = case_when(
      group == "Train" ~ "Training",
      group == "Internal Validation" ~ "Internal Validation",
      group == "External Validation" ~ "External Validation",
      TRUE ~ as.character(group)
    ),
    DFS_time = as.numeric(DFS_time),
    DFS_event = as.integer(DFS_state),
    risk_score = as.numeric(uniHEIHC),
    risk_group = factor(
      ifelse(risk_score >= 0.5, "High risk", "Low risk"),
      levels = c("Low risk", "High risk")
    ),
    age_group = ifelse(`Age>=60` == 1, ">=60 years", "<60 years"),
    T_group = ifelse(T_stage_subgroup == "T4", "T4", "T2 or T3"),
    N_group = ifelse(N_stage_subgroup == "N0", "N0", "N1 or N2"),
    TNM_group = case_when(
      TNM_stage == 2 ~ "TNM stage II",
      TNM_stage == 3 ~ "TNM stage III",
      TRUE ~ NA_character_
    ),
    VLI_group = case_when(
      vascularthrombosis == 1 ~ "VLI present",
      vascularthrombosis == 0 ~ "VLI absent",
      TRUE ~ NA_character_
    ),
    PNI_group = case_when(
      nerveinvasion == 1 ~ "Perineural invasion present",
      nerveinvasion == 0 ~ "Perineural invasion absent",
      TRUE ~ NA_character_
    ),
    stage_invasion_group = case_when(
      TNM_stage == 2 & (nerveinvasion == 1 | vascularthrombosis == 1) ~ "Stage II with any invasion",
      TNM_stage == 2 & nerveinvasion == 0 & vascularthrombosis == 0 ~ "Stage II without any invasion",
      TNM_stage == 3 & (nerveinvasion == 1 | vascularthrombosis == 1) ~ "Stage III with any invasion",
      TNM_stage == 3 & nerveinvasion == 0 & vascularthrombosis == 0 ~ "Stage III without any invasion",
      TRUE ~ NA_character_
    )
  )

cohorts <- c("Training", "Internal Validation", "External Validation")

subgroups <- list(
  list(name = "Age_lt60", title = "Age <60 years", filter_col = "age_group", filter_value = "<60 years"),
  list(name = "Age_ge60", title = "Age >=60 years", filter_col = "age_group", filter_value = ">=60 years"),
  list(name = "T_stage_4", title = "T stage = 4", filter_col = "T_group", filter_value = "T4"),
  list(name = "T_stage_2_or_3", title = "T stage = 2 or 3", filter_col = "T_group", filter_value = "T2 or T3"),
  list(name = "N_stage_0", title = "N stage = 0", filter_col = "N_group", filter_value = "N0"),
  list(name = "N_stage_1_or_2", title = "N stage = 1 or 2", filter_col = "N_group", filter_value = "N1 or N2"),
  list(name = "TNM_stage_II", title = "TNM stage II", filter_col = "TNM_group", filter_value = "TNM stage II"),
  list(name = "TNM_stage_III", title = "TNM stage III", filter_col = "TNM_group", filter_value = "TNM stage III"),
  list(name = "VLI_present", title = "Venous emboli and/or lymphatic invasion = present", filter_col = "VLI_group", filter_value = "VLI present"),
  list(name = "VLI_absent", title = "No venous emboli/lymphatic invasion", filter_col = "VLI_group", filter_value = "VLI absent"),
  list(name = "PNI_present", title = "Perineural invasion = present", filter_col = "PNI_group", filter_value = "Perineural invasion present"),
  list(name = "PNI_absent", title = "No perineural invasion", filter_col = "PNI_group", filter_value = "Perineural invasion absent"),
  list(name = "TNM_stage_II_any_invasion", title = "Stage II with perineural invasion and/or venous emboli/lymphatic invasion", filter_col = "stage_invasion_group", filter_value = "Stage II with any invasion"),
  list(name = "TNM_stage_II_no_invasion", title = "Stage II without perineural invasion or venous emboli/lymphatic invasion", filter_col = "stage_invasion_group", filter_value = "Stage II without any invasion"),
  list(name = "TNM_stage_III_any_invasion", title = "Stage III with perineural invasion and/or venous emboli/lymphatic invasion", filter_col = "stage_invasion_group", filter_value = "Stage III with any invasion"),
  list(name = "TNM_stage_III_no_invasion", title = "Stage III without perineural invasion or venous emboli/lymphatic invasion", filter_col = "stage_invasion_group", filter_value = "Stage III without any invasion")
)

style_theme <- theme_minimal() +
  theme(
    text = element_text(family = "Arial"),
    plot.title = element_text(size = 20, hjust = 0, family = "Arial"),
    axis.title.x = element_text(size = 20, family = "Arial"),
    axis.text = element_text(size = 18, family = "Arial", color = "black"),
    axis.title.y = element_text(size = 20, family = "Arial", margin = margin(r = 18)),
    legend.text = element_text(size = 16, family = "Arial"),
    legend.title = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.9, 0.9),
    legend.key.size = unit(2, "lines"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.5),
    plot.margin = margin(5.5, 8, 5.5, 18)
  )

format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) return(formatC(p, format = "e", digits = 2))
  formatC(p, format = "f", digits = 3)
}

format_p_parse <- function(p) {
  if (is.na(p)) return("italic(p) == NA")
  if (p < 0.01) return("italic(p) < 0.01")
  if (p < 0.001) {
    exponent <- as.integer(floor(log10(p)))
    mantissa <- p / (10 ^ exponent)
    return(sprintf("italic(p) == %.2f %%*%% 10^{%d}", mantissa, exponent))
  }
  sprintf("italic(p) == %.3f", p)
}

format_hr_number <- function(x) {
  if (is.na(x)) return("NA")
  if (is.infinite(x)) return("Inf")
  sprintf("%.2f", x)
}

plot_one <- function(plot_df, analysis_type, cohort_name, subgroup_title, plot_title, output_name) {
  n_low <- sum(plot_df$risk_group == "Low risk")
  n_high <- sum(plot_df$risk_group == "High risk")
  events_low <- sum(plot_df$DFS_event[plot_df$risk_group == "Low risk"] == 1)
  events_high <- sum(plot_df$DFS_event[plot_df$risk_group == "High risk"] == 1)

  output_path <- file.path(out_dir, output_name)

  if (nrow(plot_df) < 2 || n_low == 0 || n_high == 0 || length(unique(plot_df$DFS_event)) < 2) {
    return(data.frame(
      analysis_type = analysis_type,
      cohort = cohort_name,
      subgroup = subgroup_title,
      included_N = nrow(plot_df),
      low_risk_N = n_low,
      high_risk_N = n_high,
      low_risk_events = events_low,
      high_risk_events = events_high,
      HR_high_vs_low = NA_real_,
      CI_low = NA_real_,
      CI_high = NA_real_,
      logrank_p = NA_real_,
      output_pdf = NA_character_,
      note = "Skipped: insufficient patients, missing risk group, or no event variation"
    ))
  }

  fit <- survfit(Surv(DFS_time, DFS_event) ~ risk_group, data = plot_df)
  surv_diff <- survdiff(Surv(DFS_time, DFS_event) ~ risk_group, data = plot_df)
  logrank_p <- pchisq(surv_diff$chisq, length(surv_diff$n) - 1, lower.tail = FALSE)

  cox_fit <- coxph(Surv(DFS_time, DFS_event) ~ risk_group, data = plot_df)
  cox_summary <- summary(cox_fit)
  hr <- unname(cox_summary$coefficients[1, "exp(coef)"])
  ci_low <- unname(cox_summary$conf.int[1, "lower .95"])
  ci_high <- unname(cox_summary$conf.int[1, "upper .95"])
  hr_label <- sprintf(
    "HR = %s (95%% CI %s-%s)",
    format_hr_number(hr),
    format_hr_number(ci_low),
    format_hr_number(ci_high)
  )

  x_max <- ceiling(max(plot_df$DFS_time, na.rm = TRUE) / 20) * 20
  if (x_max < 20) x_max <- ceiling(max(plot_df$DFS_time, na.rm = TRUE))
  x_breaks <- seq(0, x_max, by = 20)
  x_pos <- x_max * 0.58
  y_pos <- 0.06
  stats_text_size <- 6

  km_plot <- ggsurvplot(
    fit,
    data = plot_df,
    conf.int = FALSE,
    pval = FALSE,
    risk.table = TRUE,
    legend.labs = c("Low risk", "High risk"),
    legend.title = "",
    palette = c("#ECC800", "#2E9FDF"),
    title = plot_title,
    risk.table.height = 0.2,
    surv.median.line = "none",
    ggtheme = style_theme,
    pval.size = 8,
    lwd = 1.0,
    xlim = c(0, x_max),
    break.time.by = 20,
    xlab = "Time (months)",
    ylab = "Disease-free survival probability",
    risk.table.y.text = TRUE,
    risk.table.y.text.col = TRUE,
    risk.table.text.size = 14,
    risk.table.fontsize = 6,
    risk.table.title.fontsize = 30
  )

  km_plot$plot <- km_plot$plot +
    guides(color = guide_legend(override.aes = list(linewidth = 1.0))) +
    annotate(
      "text",
      x = x_pos,
      y = y_pos + 0.07,
      label = format_p_parse(logrank_p),
      hjust = 0,
      size = stats_text_size,
      family = "Arial",
      parse = TRUE
    ) +
    annotate(
      "text",
      x = x_pos,
      y = y_pos,
      label = hr_label,
      hjust = 0,
      size = stats_text_size,
      family = "Arial"
    )

  suppressMessages({
    km_plot$table <- km_plot$table +
      coord_cartesian(xlim = c(0, x_max), clip = "off") +
      scale_x_continuous(breaks = x_breaks) +
      theme(
        text = element_text(family = "Arial"),
        axis.text = element_text(color = "black"),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_line(color = "black", linewidth = 0.5),
        plot.margin = margin(5.5, 8, 5.5, 18)
      )
  })

  aligned_plots <- cowplot::align_plots(
    km_plot$plot,
    km_plot$table,
    align = "v",
    axis = "l"
  )
  combined_plot <- cowplot::plot_grid(
    plotlist = aligned_plots,
    ncol = 1,
    rel_heights = c(0.8, 0.2),
    align = "v",
    axis = "l"
  )

  grDevices::quartz(file = output_path, type = "pdf", width = 12, height = 9, family = "Arial")
  print(combined_plot)
  dev.off()

  data.frame(
    analysis_type = analysis_type,
    cohort = cohort_name,
    subgroup = subgroup_title,
    included_N = nrow(plot_df),
    low_risk_N = n_low,
    high_risk_N = n_high,
    low_risk_events = events_low,
    high_risk_events = events_high,
    HR_high_vs_low = hr,
    CI_low = ci_low,
    CI_high = ci_high,
    logrank_p = logrank_p,
    output_pdf = output_path,
    note = ""
  )
}

summary_rows <- list()
row_i <- 1

for (cohort_name in cohorts) {
  cohort_df <- dat %>%
    filter(
      cohort == cohort_name,
      !is.na(DFS_time),
      !is.na(DFS_event),
      !is.na(risk_group)
    )
  summary_rows[[row_i]] <- plot_one(
    cohort_df,
    analysis_type = "Cohort",
    cohort_name = cohort_name,
    subgroup_title = "All patients",
    plot_title = paste0(cohort_name, " Cohort"),
    output_name = paste0(gsub(" ", "_", cohort_name), "_uniHEIHC.pdf")
  )
  row_i <- row_i + 1
}

for (subgroup in subgroups) {
  subgroup_df <- dat %>%
    filter(
      .data[[subgroup$filter_col]] == subgroup$filter_value,
      !is.na(DFS_time),
      !is.na(DFS_event),
      !is.na(risk_group)
    )
  summary_rows[[row_i]] <- plot_one(
    subgroup_df,
    analysis_type = "Pooled subgroup",
    cohort_name = "Training + Internal Validation + External Validation",
    subgroup_title = subgroup$title,
    plot_title = paste0("All Cohorts: ", subgroup$title),
    output_name = paste0("All_Cohorts_", subgroup$name, "_uniHEIHC.pdf")
  )
  row_i <- row_i + 1
}

summary_table <- bind_rows(summary_rows)
write.csv(
  summary_table,
  file.path(out_dir, "uniHEIHC_cohort_and_pooled_subgroup_KM_summary.csv"),
  row.names = FALSE
)

message("Done. Outputs saved to: ", out_dir)
