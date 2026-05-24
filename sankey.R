library(ggalluvial)
library(ggplot2)
library(dplyr)
library(readxl)
library(cowplot)
library(showtext)

font_add(
  family = "Arial",
  regular = "/System/Library/Fonts/Supplemental/Arial.ttf",
  bold = "/System/Library/Fonts/Supplemental/Arial Bold.ttf"
)
showtext_auto()

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  script_arg <- args[startsWith(args, file_arg)]
  if (length(script_arg) > 0) {
    return(dirname(normalizePath(sub(file_arg, "", script_arg[1]))))
  }
  getwd()
}

script_dir <- get_script_dir()
project_dir <- script_dir
rawdata_dir <- file.path(project_dir, "rawdata")

prediction_file <- file.path(rawdata_dir, "model_output.xlsx")
clinical_file <- file.path(rawdata_dir, "baseline.xlsx")

prediction_df <- read_excel(prediction_file, sheet = "uniHEIHC") %>%
  mutate(
    SampleID = as.character(SampleID),
    Predicted_ER_risk = if_else(label_1 >= 0.5, "High", "Low")
  )

clinical_df <- read_excel(clinical_file, sheet = 1) %>%
  mutate(ID = as.character(ID))

sankey_df <- prediction_df %>%
  left_join(clinical_df, by = c("SampleID" = "ID"), suffix = c("_prediction", "_clinical")) %>%
  mutate(
    cohort = group_prediction,
    Predicted_ER_risk = factor(Predicted_ER_risk, levels = c("Low", "High")),
    T_stage = factor(T_stage, levels = c("T2", "T3", "T4")),
    N_stage = factor(N_stage, levels = c("N0", "N1", "N2")),
    TNM_stage = recode(TNM_stage, "Ⅱ" = "II", "Ⅲ" = "III"),
    TNM_stage = factor(TNM_stage, levels = c("II", "III")),
    invasion_status = recode(invasion, "Absent" = "Invasion Absent", "Present" = "Invasion Present"),
    invasion_status = factor(invasion_status, levels = c("Invasion Absent", "Invasion Present")),
    adjuventtherapy = recode(adjuventtherapy, "不清楚" = "Unknown"),
    adjuventtherapy = factor(adjuventtherapy, levels = c("AT", "OO", "Unknown")),
    micro = factor(micro, levels = c("MSS", "MSI")),
    ER_status = recode(ER_true_label, "Absent" = "ER Absent", "Present" = "ER Present"),
    ER_status = factor(ER_status, levels = c("ER Absent", "ER Present"))
  )

if (any(is.na(sankey_df$ER_status))) {
  stop("Some prediction rows could not be matched to clinical data by SampleID/ID.")
}

stratum_fill_palette <- c(
  "Low" = "#ECC800", "High" = "#2E9FDF",
  "T2" = "#CAC1D4", "T3" = "#B092B6", "T4" = "#61496D",
  "N0" = "#F1CC74", "N1" = "#E38D26", "N2" = "#C74D26",
  "II" = "#A1D99B", "III" = "#31A354",
  "Invasion Absent" = "#FFE6FA", "Invasion Present" = "#FFC0F3",
  "ER Absent" = "#F28E2B", "ER Present" = "#4E79A7",
  "AT" = "#C2900F", "OO" = "#E6D3A0", "Unknown" = "#CCCCCC",
  "MSS" = "#76B7B2", "MSI" = "#E15759"
)

legend_df <- tibble::tribble(
  ~group_order, ~group, ~level_order, ~level, ~label,
  1, "Predicted\nRisk", 1, "Low", "Low",
  1, "Predicted\nRisk", 2, "High", "High",
  2, "T Stage", 1, "T2", "T2",
  2, "T Stage", 2, "T3", "T3",
  2, "T Stage", 3, "T4", "T4",
  3, "N Stage", 1, "N0", "N0",
  3, "N Stage", 2, "N1", "N1",
  3, "N Stage", 3, "N2", "N2",
  4, "TNM\nStage", 1, "II", "II",
  4, "TNM\nStage", 2, "III", "III",
  5, "Invasion", 1, "Invasion Absent", "No",
  5, "Invasion", 2, "Invasion Present", "Yes",
  6, "Microsatellite\nstatus", 1, "MSS", "MSS",
  6, "Microsatellite\nstatus", 2, "MSI", "MSI",
  7, "ER", 1, "ER Absent", "Absent",
  7, "ER", 2, "ER Present", "Present"
) %>%
  mutate(
    x = group_order,
    y = 3.72 - level_order * 0.56,
    fill = stratum_fill_palette[level]
  )

build_legend_plot <- function() {
  title_df <- legend_df %>%
    distinct(group_order, group) %>%
    mutate(x = group_order, y = 4.65)

  ggplot(legend_df) +
    geom_tile(
      aes(x = x - 0.18, y = y, fill = fill),
      width = 0.18,
      height = 0.56
    ) +
    geom_text(
      aes(x = x + 0.02, y = y, label = label),
      hjust = 0,
      size = 16 / .pt,
      family = "Arial",
      color = "black"
    ) +
    geom_text(
      data = title_df,
      aes(x = x - 0.45, y = y, label = group),
      hjust = 0,
      vjust = 1,
      size = 16 / .pt,
      family = "Arial",
      color = "black"
    ) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(0.35, 7.65), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.10, 4.95), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(
      text = element_text(family = "Arial", size = 16, color = "black"),
      plot.margin = margin(5, 20, 5, 20),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

draw_sankey <- function(plot_df, output_file, title) {
  sankey_plot <- ggplot(
      plot_df,
      aes(
        axis1 = Predicted_ER_risk,
        axis2 = T_stage,
        axis3 = N_stage,
        axis4 = TNM_stage,
        axis5 = invasion_status,
        axis6 = micro,
        axis7 = ER_status
      )
    ) +
      geom_alluvium(
        aes(fill = Predicted_ER_risk),
        width = 1 / 4,
        alpha = 0.7,
        color = NA
      ) +
      geom_stratum(
        aes(fill = after_stat(stratum)),
        width = 1 / 2.5,
        color = "black",
        linewidth = 0.8
      ) +
      scale_fill_manual(values = stratum_fill_palette, guide = "none") +
      scale_x_discrete(
        limits = c(
          "Predicted ER Risk", "T Stage", "N Stage", "TNM Stage",
          "Invasion", "Microsatellite Status", "ER Status"
        ),
        labels = c(
          "Predicted ER Risk" = "Predicted\nER Risk",
          "T Stage" = "T Stage",
          "N Stage" = "N Stage",
          "TNM Stage" = "TNM Stage",
          "Invasion" = "Invasion",
          "Microsatellite Status" = "Microsatellite\nStatus",
          "ER Status" = "ER Status"
        ),
        expand = c(0.03, 0.03)
      ) +
      labs(title = title, x = NULL, y = NULL) +
      theme_minimal(base_family = "Arial", base_size = 16) +
      theme(
        text = element_text(family = "Arial", size = 16, color = "black"),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16, color = "black"),
        axis.text.x = element_text(family = "Arial", size = 16, color = "black", margin = margin(t = 8)),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid = element_blank(),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA),
        plot.margin = margin(20, 35, 20, 35)
      )
  legend_plot <- build_legend_plot()
  pdf(output_file, width = 14, height = 9.5, bg = "white")
  showtext_begin()
  combined_plot <- suppressWarnings(
    plot_grid(
      sankey_plot,
      legend_plot,
      ncol = 1,
      rel_heights = c(3.9, 1.25),
      align = "v"
    )
  )
  suppressWarnings(print(combined_plot))
  showtext_end()
  dev.off()
}

training_df <- sankey_df %>% filter(cohort == "train")
validation_df <- sankey_df %>% filter(cohort %in% c("internal", "external"))

draw_sankey(
  training_df,
  file.path(script_dir, "sankey_training_uniHEIHC.pdf"),
  "Training Cohort"
)

draw_sankey(
  validation_df,
  file.path(script_dir, "sankey_validation_uniHEIHC.pdf"),
  "Internal and External Validation Cohorts"
)

message("Training rows: ", nrow(training_df))
message("Validation rows: ", nrow(validation_df))
