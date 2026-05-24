try(Sys.setlocale("LC_ALL", "zh_CN.UTF-8"), silent = TRUE)
try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE)
try(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"), silent = TRUE)

library(readxl)
library(pROC)
library(tidyverse)
library(ggplot2)
library(reshape2)

# Figure S2: pairwise DeLong tests among integrated HE+Ki-67 models
# constructed with three patch encoders (CONCH, ResNet50, UNI).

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
input_file <- file.path(data_dir, "model_output.xlsx")
output_dir <- file.path(project_dir, "outputs", "delong")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Define cohorts and encoder-specific HE+Ki-67 sheets.
cohort_levels <- c("train", "internal", "external")
cohort_names <- c(
  train = "Training",
  internal = "Internal Validation",
  external = "External Validation"
)

model_info <- tibble::tribble(
  ~model,     ~sheet,
  "CONCH",    "conchHEIHC",
  "ResNet50", "resnetHEIHC",
  "UNI",      "uniHEIHC"
)

model_names <- model_info$model
# Upper-triangle/non-redundant 2 x 2 display.
# ggplot displays the second y-axis level above the first, so the self-comparison
# blank cell (UNI vs UNI) appears in the top-left corner of the PDF.
# plot_rows <- c("CONCH", "ResNet50")
# plot_cols <- c("ResNet50", "UNI")

plot_rows <- c("ResNet50", "UNI") #ggplot 的 y 轴会把第二个 level 显示在上方，所以 plot_rows 里第二个 "UNI" 会出现在最上面；同时 plot_cols 第一个是 "UNI"，于是左上角就是 UNI vs UNI 空白格
plot_cols <- c("UNI","CONCH")

plot_font <- "sans"
matrix_text_size_pt <- 28

format_p <- function(p) {
  ifelse(
    is.na(p), NA_character_,
    ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
  )
}

normalize_cohort <- function(x) {
  x <- tolower(trimws(as.character(x)))
  dplyr::case_when(
    x %in% c("train", "training", "training cohort") ~ "train",
    stringr::str_detect(x, "^internal") ~ "internal",
    stringr::str_detect(x, "^external") ~ "external",
    TRUE ~ x
  )
}

# 2. Read all encoder-specific predictions and standardize sample/cohort labels.
prediction_list <- vector("list", nrow(model_info))
names(prediction_list) <- model_info$model

for (i in seq_len(nrow(model_info))) {
  prediction_list[[model_info$model[i]]] <- readxl::read_excel(input_file, sheet = model_info$sheet[i]) %>%
    transmute(
      SampleID = trimws(as.character(SampleID)),
      group = normalize_cohort(group),
      true_label = as.integer(true_label),
      score = as.numeric(label_1)
    )
}

# 3. Build one paired analysis table per cohort.
cohort_data <- list()
validation_summary <- tibble()

for (cohort in cohort_levels) {
  cohort_df <- prediction_list[["UNI"]] %>%
    filter(group == cohort) %>%
    select(SampleID, group, true_label) %>%
    rename(y_true = true_label)

  for (model in model_names) {
    model_df <- prediction_list[[model]] %>%
      filter(group == cohort) %>%
      select(SampleID, score, true_label) %>%
      rename(!!model := score, !!paste0(model, "_true_label") := true_label)

    cohort_df <- cohort_df %>%
      inner_join(model_df, by = "SampleID")
  }

  label_cols <- c("y_true", paste0(model_names, "_true_label"))
  label_mismatch_count <- sum(vapply(
    label_cols,
    function(col) sum(!is.na(cohort_df[[col]]) & cohort_df[[col]] != cohort_df$y_true),
    numeric(1)
  ))

  if (nrow(cohort_df) < 5 || length(unique(cohort_df$y_true)) < 2) {
    stop("Cohort ", cohort, " has insufficient samples or only one outcome class.")
  }
  if (label_mismatch_count > 0) {
    stop("Cohort ", cohort, " has label mismatches across encoder sheets.")
  }
  if (any(!complete.cases(cohort_df[, c("y_true", model_names)]))) {
    stop("Cohort ", cohort, " has missing labels or prediction scores.")
  }

  cohort_data[[cohort]] <- cohort_df
  validation_summary <- bind_rows(
    validation_summary,
    tibble(
      Cohort = cohort,
      Cohort_label = cohort_names[[cohort]],
      N = nrow(cohort_df),
      Events = sum(cohort_df$y_true == 1),
      Non_events = sum(cohort_df$y_true == 0),
      Prediction_sheet_label_mismatches = label_mismatch_count
    )
  )
}

# 4. Paired DeLong tests: CONCH vs ResNet50, CONCH vs UNI, ResNet50 vs UNI.
results <- tibble()
auc_summary <- tibble()

for (cohort in cohort_levels) {
  cat("Processing cohort:", cohort, "\n")

  group_data <- cohort_data[[cohort]]
  true_label <- group_data$y_true

  rocs <- list()
  for (model in model_names) {
    rocs[[model]] <- pROC::roc(
      response = true_label,
      predictor = group_data[[model]],
      levels = c(0, 1),
      direction = "<",
      quiet = TRUE
    )

    auc_summary <- bind_rows(
      auc_summary,
      tibble(
        Cohort = cohort,
        Cohort_label = cohort_names[[cohort]],
        Model = model,
        AUC = as.numeric(pROC::auc(rocs[[model]])),
        N = nrow(group_data),
        Events = sum(true_label == 1),
        Non_events = sum(true_label == 0)
      )
    )
  }

  model_pairs <- combn(model_names, 2, simplify = FALSE)

  cohort_results <- tibble()
  for (pair in model_pairs) {
    model_a <- pair[1]
    model_b <- pair[2]

    test_result <- pROC::roc.test(
      rocs[[model_a]],
      rocs[[model_b]],
      method = "delong",
      paired = TRUE
    )

    cohort_results <- bind_rows(
      cohort_results,
      tibble(
        Cohort = cohort,
        Cohort_label = cohort_names[[cohort]],
        ModelA = model_a,
        ModelB = model_b,
        AUC_ModelA = as.numeric(pROC::auc(rocs[[model_a]])),
        AUC_ModelB = as.numeric(pROC::auc(rocs[[model_b]])),
        AUC_diff_ModelA_minus_ModelB = as.numeric(pROC::auc(rocs[[model_a]])) - as.numeric(pROC::auc(rocs[[model_b]])),
        Z.score = as.numeric(test_result$statistic),
        P.value.raw = as.numeric(test_result$p.value)
      )
    )
  }

  cohort_results <- cohort_results %>%
    mutate(
      P.value.adjusted.BH = p.adjust(P.value.raw, method = "BH"),
      P.raw.display = format_p(P.value.raw),
      P.adjusted.BH.display = format_p(P.value.adjusted.BH)
    )

  results <- bind_rows(results, cohort_results)
}

# 5. Generate upper-triangle/non-redundant 2 x 2 heatmaps.
make_plot_matrix <- function(cohort, value_col) {
  mat <- matrix(NA_real_, nrow = length(plot_rows), ncol = length(plot_cols))
  rownames(mat) <- plot_rows
  colnames(mat) <- plot_cols

  cohort_results <- results %>% filter(Cohort == cohort)
  for (i in seq_len(nrow(cohort_results))) {
    model_a <- cohort_results$ModelA[i]
    model_b <- cohort_results$ModelB[i]
    value <- cohort_results[[value_col]][i]

    if (model_a %in% plot_rows && model_b %in% plot_cols) {
      mat[model_a, model_b] <- value
    } else if (model_b %in% plot_rows && model_a %in% plot_cols) {
      mat[model_b, model_a] <- value
    }
  }

  mat
}

for (cohort in cohort_levels) {
  p_matrix <- make_plot_matrix(cohort, "P.value.raw")
  # p_matrix <- make_plot_matrix(cohort, "P.value.adjusted.BH")
  

  melted_mat <- reshape2::melt(p_matrix, varnames = c("Var1", "Var2"), value.name = "value") %>%
    filter(!is.na(value)) %>%
    mutate(
      Var1 = factor(Var1, levels = plot_rows),
      Var2 = factor(Var2, levels = plot_cols),
      text_color = ifelse(value < 0.25 | value > 0.75, "white", "black"),
      label = format_p(value)
    )

  cohort_auc <- auc_summary %>%
    filter(Cohort == cohort) %>%
    mutate(label = sprintf("%s=%.3f", Model, AUC)) %>%
    pull(label) %>%
    paste(collapse = "; ")

  p <- ggplot(melted_mat, aes(x = Var2, y = Var1, fill = value)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(
      aes(label = label, color = text_color),
      size = matrix_text_size_pt / ggplot2::.pt,
      fontface = "plain",
      family = plot_font
    ) +
    scale_color_identity() +
    scale_fill_gradientn(
      colours = c("#6a0624", "#8b0824", "#b71c2c", "#feab88", "#fbd2bc",
                  "#c7e0ed", "#6fafd2", "#327db7", "#134b87", "#053061"),
      values = scales::rescale(c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1)),
      limits = c(0, 1),
      na.value = "grey90",
      guide = guide_colorbar(reverse = FALSE)
    ) +
    labs(
      title = paste(cohort_names[[cohort]], "Cohort"),
      subtitle = paste0("AUC: ", cohort_auc),
      x = "",
      y = "",
      fill = "P-value"
    ) +
    theme_minimal(base_family = plot_font) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 22, family = plot_font, color = "black"),
      axis.text.y = element_text(size = 22, family = plot_font, color = "black"),
      legend.text = element_text(size = 22, family = plot_font),
      legend.title = element_text(size = 22, family = plot_font),
      plot.title = element_text(hjust = 0.5, size = 36, family = plot_font),
      plot.subtitle = element_text(hjust = 0.5, size = 12, family = plot_font, color = "black"),
      panel.grid = element_blank(),
      legend.position = "right"
    ) +
    coord_fixed()

  ggsave(
    filename = file.path(output_dir, paste0("Delong_", cohort, ".pdf")),
    plot = p,
    device = "pdf",
    width = 10,
    height = 8,
    dpi = 300
  )
}

# 6. Save summary files with raw and BH-adjusted p values.
write.csv(
  results,
  file.path(output_dir, "Delong_pairwise_results.csv"),
  row.names = FALSE
)

write.csv(
  auc_summary,
  file.path(output_dir, "Delong_auc_summary.csv"),
  row.names = FALSE
)

write.csv(
  validation_summary,
  file.path(output_dir, "Delong_data_validation.csv"),
  row.names = FALSE
)

cat("\nAUC summary:\n")
print(auc_summary %>% mutate(AUC = round(AUC, 6)))

cat("\nPairwise DeLong summary with raw and BH-adjusted p values:\n")
print(
  results %>%
    mutate(
      AUC_ModelA = round(AUC_ModelA, 6),
      AUC_ModelB = round(AUC_ModelB, 6),
      AUC_diff_ModelA_minus_ModelB = round(AUC_diff_ModelA_minus_ModelB, 6),
      P.value.raw = signif(P.value.raw, 6),
      P.value.adjusted.BH = signif(P.value.adjusted.BH, 6)
    )
)

cat("\nData validation summary:\n")
print(validation_summary)


# 7. Additional analysis: UNI HE, UNI IHC, UNI HE+IHC, and Clinical model.
# Output files use the "uni_vs_clinic" prefix.

uni_vs_clinic_prefix <- "uni_vs_clinic"
uni_vs_clinic_model_info <- tibble::tribble(
  ~model,      ~sheet,
  "uni HE",    "uniHE",
  "uniIHC",    "uniIHC",
  "uniHEIHC",  "uniHEIHC",
  "Clinical",  "clinical"
)

uni_vs_clinic_model_names <- uni_vs_clinic_model_info$model
uni_vs_clinic_plot_rows <- uni_vs_clinic_model_names[-length(uni_vs_clinic_model_names)]
uni_vs_clinic_plot_cols <- uni_vs_clinic_model_names[-1]

uni_vs_clinic_prediction_list <- vector("list", nrow(uni_vs_clinic_model_info))
names(uni_vs_clinic_prediction_list) <- uni_vs_clinic_model_info$model

for (i in seq_len(nrow(uni_vs_clinic_model_info))) {
  uni_vs_clinic_prediction_list[[uni_vs_clinic_model_info$model[i]]] <-
    readxl::read_excel(input_file, sheet = uni_vs_clinic_model_info$sheet[i]) %>%
    transmute(
      SampleID = trimws(as.character(SampleID)),
      group = normalize_cohort(group),
      true_label = as.integer(true_label),
      score = as.numeric(label_1)
    )
}

uni_vs_clinic_cohort_data <- list()
uni_vs_clinic_validation_summary <- tibble()

for (cohort in cohort_levels) {
  cohort_df <- uni_vs_clinic_prediction_list[["uniHEIHC"]] %>%
    filter(group == cohort) %>%
    select(SampleID, group, true_label) %>%
    rename(y_true = true_label)

  for (model in uni_vs_clinic_model_names) {
    model_df <- uni_vs_clinic_prediction_list[[model]] %>%
      filter(group == cohort) %>%
      select(SampleID, score, true_label) %>%
      rename(!!model := score, !!paste0(model, "_true_label") := true_label)

    cohort_df <- cohort_df %>%
      inner_join(model_df, by = "SampleID")
  }

  label_cols <- c("y_true", paste0(uni_vs_clinic_model_names, "_true_label"))
  label_mismatch_count <- sum(vapply(
    label_cols,
    function(col) sum(!is.na(cohort_df[[col]]) & cohort_df[[col]] != cohort_df$y_true),
    numeric(1)
  ))

  if (nrow(cohort_df) < 5 || length(unique(cohort_df$y_true)) < 2) {
    stop("Cohort ", cohort, " has insufficient samples or only one outcome class in ", uni_vs_clinic_prefix, ".")
  }
  if (label_mismatch_count > 0) {
    stop("Cohort ", cohort, " has label mismatches across model sheets in ", uni_vs_clinic_prefix, ".")
  }
  if (any(!complete.cases(cohort_df[, c("y_true", uni_vs_clinic_model_names)]))) {
    stop("Cohort ", cohort, " has missing labels or prediction scores in ", uni_vs_clinic_prefix, ".")
  }

  uni_vs_clinic_cohort_data[[cohort]] <- cohort_df
  uni_vs_clinic_validation_summary <- bind_rows(
    uni_vs_clinic_validation_summary,
    tibble(
      Cohort = cohort,
      Cohort_label = cohort_names[[cohort]],
      N = nrow(cohort_df),
      Events = sum(cohort_df$y_true == 1),
      Non_events = sum(cohort_df$y_true == 0),
      Prediction_sheet_label_mismatches = label_mismatch_count
    )
  )
}

uni_vs_clinic_results <- tibble()
uni_vs_clinic_auc_summary <- tibble()

for (cohort in cohort_levels) {
  cat("Processing ", uni_vs_clinic_prefix, " cohort: ", cohort, "\n", sep = "")

  group_data <- uni_vs_clinic_cohort_data[[cohort]]
  true_label <- group_data$y_true

  rocs <- list()
  for (model in uni_vs_clinic_model_names) {
    rocs[[model]] <- pROC::roc(
      response = true_label,
      predictor = group_data[[model]],
      levels = c(0, 1),
      direction = "<",
      quiet = TRUE
    )

    uni_vs_clinic_auc_summary <- bind_rows(
      uni_vs_clinic_auc_summary,
      tibble(
        Cohort = cohort,
        Cohort_label = cohort_names[[cohort]],
        Model = model,
        AUC = as.numeric(pROC::auc(rocs[[model]])),
        N = nrow(group_data),
        Events = sum(true_label == 1),
        Non_events = sum(true_label == 0)
      )
    )
  }

  model_pairs <- combn(uni_vs_clinic_model_names, 2, simplify = FALSE)

  cohort_results <- tibble()
  for (pair in model_pairs) {
    model_a <- pair[1]
    model_b <- pair[2]

    test_result <- pROC::roc.test(
      rocs[[model_a]],
      rocs[[model_b]],
      method = "delong",
      paired = TRUE
    )

    cohort_results <- bind_rows(
      cohort_results,
      tibble(
        Cohort = cohort,
        Cohort_label = cohort_names[[cohort]],
        ModelA = model_a,
        ModelB = model_b,
        AUC_ModelA = as.numeric(pROC::auc(rocs[[model_a]])),
        AUC_ModelB = as.numeric(pROC::auc(rocs[[model_b]])),
        AUC_diff_ModelA_minus_ModelB = as.numeric(pROC::auc(rocs[[model_a]])) - as.numeric(pROC::auc(rocs[[model_b]])),
        Z.score = as.numeric(test_result$statistic),
        P.value.raw = as.numeric(test_result$p.value)
      )
    )
  }

  cohort_results <- cohort_results %>%
    mutate(
      P.value.adjusted.BH = p.adjust(P.value.raw, method = "BH"),
      P.raw.display = format_p(P.value.raw),
      P.adjusted.BH.display = format_p(P.value.adjusted.BH)
    )

  uni_vs_clinic_results <- bind_rows(uni_vs_clinic_results, cohort_results)
}

make_uni_vs_clinic_plot_matrix <- function(cohort, value_col) {
  mat <- matrix(
    NA_real_,
    nrow = length(uni_vs_clinic_plot_rows),
    ncol = length(uni_vs_clinic_plot_cols)
  )
  rownames(mat) <- uni_vs_clinic_plot_rows
  colnames(mat) <- uni_vs_clinic_plot_cols

  cohort_results <- uni_vs_clinic_results %>% filter(Cohort == cohort)
  for (i in seq_len(nrow(cohort_results))) {
    model_a <- cohort_results$ModelA[i]
    model_b <- cohort_results$ModelB[i]
    value <- cohort_results[[value_col]][i]

    if (model_a %in% uni_vs_clinic_plot_rows && model_b %in% uni_vs_clinic_plot_cols) {
      mat[model_a, model_b] <- value
    } else if (model_b %in% uni_vs_clinic_plot_rows && model_a %in% uni_vs_clinic_plot_cols) {
      mat[model_b, model_a] <- value
    }
  }

  mat
}

for (cohort in cohort_levels) {
  p_matrix <- make_uni_vs_clinic_plot_matrix(cohort, "P.value.raw")

  melted_mat <- reshape2::melt(p_matrix, varnames = c("Var1", "Var2"), value.name = "value") %>%
    filter(!is.na(value)) %>%
    mutate(
      Var1 = factor(Var1, levels = uni_vs_clinic_plot_rows),
      Var2 = factor(Var2, levels = uni_vs_clinic_plot_cols),
      text_color = ifelse(value < 0.25 | value > 0.75, "white", "black"),
      label = format_p(value)
    )

  cohort_auc <- uni_vs_clinic_auc_summary %>%
    filter(Cohort == cohort) %>%
    mutate(label = sprintf("%s=%.3f", Model, AUC)) %>%
    pull(label) %>%
    paste(collapse = "; ")

  p <- ggplot(melted_mat, aes(x = Var2, y = Var1, fill = value)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(
      aes(label = label, color = text_color),
      size = matrix_text_size_pt / ggplot2::.pt,
      fontface = "plain",
      family = plot_font
    ) +
    scale_color_identity() +
    scale_fill_gradientn(
      colours = c("#6a0624", "#8b0824", "#b71c2c", "#feab88", "#fbd2bc",
                  "#c7e0ed", "#6fafd2", "#327db7", "#134b87", "#053061"),
      values = scales::rescale(c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1)),
      limits = c(0, 1),
      na.value = "grey90",
      guide = guide_colorbar(reverse = FALSE)
    ) +
    labs(
      title = paste(cohort_names[[cohort]], "Cohort"),
      subtitle = paste0("AUC: ", cohort_auc),
      x = "",
      y = "",
      fill = "P-value"
    ) +
    theme_minimal(base_family = plot_font) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 22, family = plot_font, color = "black"),
      axis.text.y = element_text(size = 22, family = plot_font, color = "black"),
      legend.text = element_text(size = 22, family = plot_font),
      legend.title = element_text(size = 22, family = plot_font),
      plot.title = element_text(hjust = 0.5, size = 36, family = plot_font),
      plot.subtitle = element_text(hjust = 0.5, size = 12, family = plot_font, color = "black"),
      panel.grid = element_blank(),
      legend.position = "right"
    ) +
    coord_fixed()

  ggsave(
    filename = file.path(output_dir, paste0(uni_vs_clinic_prefix, "_Delong_", cohort, ".pdf")),
    plot = p,
    device = "pdf",
    width = 10,
    height = 8,
    dpi = 300
  )
}

write.csv(
  uni_vs_clinic_results,
  file.path(output_dir, paste0(uni_vs_clinic_prefix, "_Delong_pairwise_results.csv")),
  row.names = FALSE
)

write.csv(
  uni_vs_clinic_auc_summary,
  file.path(output_dir, paste0(uni_vs_clinic_prefix, "_Delong_auc_summary.csv")),
  row.names = FALSE
)

write.csv(
  uni_vs_clinic_validation_summary,
  file.path(output_dir, paste0(uni_vs_clinic_prefix, "_Delong_data_validation.csv")),
  row.names = FALSE
)

cat("\nuni_vs_clinic AUC summary:\n")
print(uni_vs_clinic_auc_summary %>% mutate(AUC = round(AUC, 6)))

cat("\nuni_vs_clinic pairwise DeLong summary with raw and BH-adjusted p values:\n")
print(
  uni_vs_clinic_results %>%
    mutate(
      AUC_ModelA = round(AUC_ModelA, 6),
      AUC_ModelB = round(AUC_ModelB, 6),
      AUC_diff_ModelA_minus_ModelB = round(AUC_diff_ModelA_minus_ModelB, 6),
      P.value.raw = signif(P.value.raw, 6),
      P.value.adjusted.BH = signif(P.value.adjusted.BH, 6)
    )
)

cat("\nuni_vs_clinic data validation summary:\n")
print(uni_vs_clinic_validation_summary)
