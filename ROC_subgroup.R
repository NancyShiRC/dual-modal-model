# Subgroup ROC analysis based on model_output.xlsx and baseline.xlsx.
#
# true_label: 0 = negative, 1 = positive
# Higher label_1 means higher risk.

try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE)
try(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"), silent = TRUE)

library(readxl)
library(dplyr)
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

prediction_file <- file.path(data_dir, "model_output.xlsx")
clinical_file <- file.path(data_dir, "baseline.xlsx")
output_dir <- file.path(project_dir, "outputs", "ROC")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 默认对应原脚本中的 Clinical / HE / IHC / HEIHC。
# 如果需要画 conch 或 resnet，把 uniHE/uniIHC/uniHEIHC 改成对应 sheet 名即可。
model_sheets <- c(
  Clinical = "clinical",
  HE = "uniHE",
  `Ki-67` = "uniIHC",
  `HE + Ki-67` = "uniHEIHC"
)

model_colors <- c(
  Clinical = "#E69F00",
  HE = "#5e65e6",
  `Ki-67` = "#418e8d",
  `HE + Ki-67` = "#fc0000"
)

format_auc <- function(x) {
  sprintf("%.3f", as.numeric(x))
}

normalize_id <- function(x) {
  trimws(as.character(x))
}

normalize_true_label <- function(x) {
  label <- as.integer(as.character(x))
  if (any(!label %in% c(0L, 1L), na.rm = TRUE)) {
    stop("true_label must be coded as 0 = negative and 1 = positive.")
  }
  label
}

read_prediction_sheet <- function(sheet_name, model_name) {
  df <- read_excel(prediction_file, sheet = sheet_name)
  required_cols <- c("SampleID", "true_label", "label_1")
  missing_cols <- setdiff(required_cols, names(df))
  if (length(missing_cols) > 0) {
    stop(
      "Missing columns in sheet ",
      sheet_name,
      ": ",
      paste(missing_cols, collapse = ", ")
    )
  }

  df %>%
    transmute(
      SampleID = normalize_id(.data$SampleID),
      true_label = normalize_true_label(.data$true_label),
      !!model_name := as.numeric(.data$label_1)
    )
}

load_prediction_data <- function() {
  pred_list <- Map(read_prediction_sheet, model_sheets, names(model_sheets))

  merged <- Reduce(function(x, y) {
    full_join(x, y, by = c("SampleID", "true_label"))
  }, pred_list)

  duplicated_ids <- merged$SampleID[duplicated(merged$SampleID)]
  if (length(duplicated_ids) > 0) {
    stop("Duplicated SampleID in merged prediction data: ", duplicated_ids[1])
  }

  merged
}

load_clinical_data <- function() {
  raw <- read_excel(clinical_file, sheet = 1)
  required_cols <- c(
    "ID",
    "Sex",
    "Age",
    "T_stage",
    "N_stage",
    "TNM_stage",
    "Venous emboli and/or lymphatic invasion",
    "Perineural invasion"
  )
  missing_cols <- setdiff(required_cols, names(raw))
  if (length(missing_cols) > 0) {
    stop("Missing clinical columns: ", paste(missing_cols, collapse = ", "))
  }

  raw %>%
    transmute(
      SampleID = normalize_id(.data$ID),
      Sex = as.character(.data$Sex),
      Age = as.numeric(.data$Age),
      T_stage = as.character(.data$T_stage),
      N_stage = as.character(.data$N_stage),
      TNM_stage = as.character(.data$TNM_stage),
      vascular_invasion = as.character(.data[["Venous emboli and/or lymphatic invasion"]]),
      perineural_invasion = as.character(.data[["Perineural invasion"]])
    )
}

prepare_analysis_data <- function() {
  prediction_data <- load_prediction_data()
  clinical_data <- load_clinical_data()

  analysis_data <- prediction_data %>%
    inner_join(clinical_data, by = "SampleID")

  if (nrow(analysis_data) == 0) {
    stop("No matched samples between prediction and clinical files.")
  }

  analysis_data
}

calc_rocs <- function(df) {
  required_cols <- c("true_label", names(model_sheets))
  df <- df %>%
    select(all_of(required_cols)) %>%
    filter(if_all(everything(), ~ !is.na(.x)))

  n_event <- sum(df$true_label == 1L)
  n_nonevent <- sum(df$true_label == 0L)

  if (n_event == 0 || n_nonevent == 0) {
    stop("Each subgroup must contain both event and non-event cases.")
  }

  rocs <- lapply(names(model_sheets), function(model_name) {
    roc(
      response = df$true_label,
      predictor = df[[model_name]],
      levels = c(0, 1),
      direction = "<",
      quiet = TRUE
    )
  })
  names(rocs) <- names(model_sheets)

  list(
    rocs = rocs,
    n = nrow(df),
    event = n_event,
    nonevent = n_nonevent
  )
}

make_auc_rows <- function(roc_result, subgroup_variable, subgroup_label) {
  bind_rows(lapply(names(roc_result$rocs), function(model_name) {
    ci <- ci.auc(roc_result$rocs[[model_name]], method = "delong")

    data.frame(
      subgroup_variable = subgroup_variable,
      subgroup = subgroup_label,
      n = roc_result$n,
      event = roc_result$event,
      non_event = roc_result$nonevent,
      model = model_name,
      auc = as.numeric(ci[2]),
      ci_lower = as.numeric(ci[1]),
      ci_upper = as.numeric(ci[3]),
      auc_95ci = paste0(
        format_auc(ci[2]),
        " (95% CI ",
        format_auc(ci[1]),
        "-",
        format_auc(ci[3]),
        ")"
      ),
      stringsAsFactors = FALSE
    )
  }))
}

make_delong_rows <- function(roc_result, subgroup_variable, subgroup_label) {
  model_pairs <- combn(names(roc_result$rocs), 2, simplify = FALSE)

  rows <- bind_rows(lapply(model_pairs, function(pair) {
    test <- roc.test(
      roc_result$rocs[[pair[1]]],
      roc_result$rocs[[pair[2]]],
      paired = TRUE,
      method = "delong"
    )

    auc_1 <- as.numeric(auc(roc_result$rocs[[pair[1]]]))
    auc_2 <- as.numeric(auc(roc_result$rocs[[pair[2]]]))

    data.frame(
      subgroup_variable = subgroup_variable,
      subgroup = subgroup_label,
      n = roc_result$n,
      event = roc_result$event,
      non_event = roc_result$nonevent,
      model_1 = pair[1],
      model_2 = pair[2],
      auc_1 = auc_1,
      auc_2 = auc_2,
      auc_difference = auc_1 - auc_2,
      statistic = unname(as.numeric(test$statistic)),
      p_value = test$p.value,
      method = test$method,
      stringsAsFactors = FALSE
    )
  }))

  rows$p_adjust_BH_within_subgroup <- p.adjust(rows$p_value, method = "BH")
  rows
}

plot_subgroup_roc <- function(roc_result, title, output_file) {
  pdf(output_file, width = 7.75, height = 8, family = "sans", pointsize = 8)
  on.exit(dev.off(), add = TRUE)

  first_model <- names(model_sheets)[1]
  plot(
    roc_result$rocs[[first_model]],
    main = title,
    cex.main = 3,
    legacy.axes = TRUE,
    xlab = "1 - Specificity",
    cex.lab = 2.5,
    ylab = "Sensitivity",
    col = model_colors[[first_model]],
    grid = FALSE,
    print.auc = FALSE,
    auc.polygon = FALSE,
    max.auc.polygon = FALSE,
    lwd = 4.5,
    cex.axis = 2,
    mgp = c(4, 1, 0),
    mar = c(6, 6, 6, 4),
    tcl = -0.3
  )

  for (model_name in names(model_sheets)[-1]) {
    plot(
      roc_result$rocs[[model_name]],
      add = TRUE,
      col = model_colors[[model_name]],
      lwd = 4.5 #线条粗细
    )
  }

  legend_text <- sapply(names(model_sheets), function(model_name) {
    paste0(model_name, " AUC = ", format_auc(auc(roc_result$rocs[[model_name]])))
  })

  legend(
    x = 0.65,
    y = 0.25,
    legend = legend_text,
    col = model_colors[names(model_sheets)],
    lty = 1,
    lwd = 4.5,
    cex = 2.5,
    box.lty = 0,
    bg = rgb(1, 1, 1, 0.8),
    x.intersp = 0.8,
    y.intersp = 1.1,
    text.width = 0.38
  )
}

build_subgroup_specs <- function(df) {
  list(
    list(variable = "Sex", label = "Male", file = "ROC_Sex_Male.pdf", title = "Male", rows = df$Sex == "Male"),
    list(variable = "Sex", label = "Female", file = "ROC_Sex_Female.pdf", title = "Female", rows = df$Sex == "Female"),
    list(variable = "Age", label = "Age < 60", file = "ROC_Age_lt60.pdf", title = "Age < 60", rows = df$Age < 60),
    list(variable = "Age", label = "Age >= 60", file = "ROC_Age_ge60.pdf", title = "Age >= 60", rows = df$Age >= 60),
    list(variable = "T_stage", label = "T2-3", file = "ROC_T2-3.pdf", title = "T2-3", rows = df$T_stage %in% c("T2", "T3")),
    list(variable = "T_stage", label = "T4", file = "ROC_T4.pdf", title = "T4", rows = df$T_stage == "T4"),
    list(variable = "N_stage", label = "N0", file = "ROC_N0.pdf", title = "N0", rows = df$N_stage == "N0"),
    list(variable = "N_stage", label = "N1-2", file = "ROC_N1-2.pdf", title = "N1-2", rows = df$N_stage %in% c("N1", "N2")),
    list(variable = "TNM_stage", label = "Stage II", file = "ROC_Stage_II.pdf", title = "Stage II", rows = df$TNM_stage %in% c("II", "Ⅱ", "2")),
    list(variable = "TNM_stage", label = "Stage III", file = "ROC_Stage_III.pdf", title = "Stage III", rows = df$TNM_stage %in% c("III", "Ⅲ", "3")),
    list(variable = "vascular_invasion", label = "No venous emboli or lymphatic invasion", file = "ROC_no_vascular_invasion.pdf", title = "No venous emboli or lymphatic invasion", rows = df$vascular_invasion == "Absent"),
    list(variable = "vascular_invasion", label = "Venous emboli and/or lymphatic invasion", file = "ROC_vascular_invasion.pdf", title = "Venous emboli and/or lymphatic invasion", rows = df$vascular_invasion == "Present"),
    list(variable = "perineural_invasion", label = "No perineural invasion", file = "ROC_no_perineural_invasion.pdf", title = "No perineural invasion", rows = df$perineural_invasion == "Absent"),
    list(variable = "perineural_invasion", label = "Perineural invasion", file = "ROC_perineural_invasion.pdf", title = "Perineural invasion", rows = df$perineural_invasion == "Present")
  )
}

write_results <- function(auc_summary, delong_summary) {
  csv_auc <- file.path(output_dir, "subgroup_ROC_AUC_summary.csv")
  csv_delong <- file.path(output_dir, "subgroup_ROC_DeLong_tests.csv")
  write.csv(auc_summary, csv_auc, row.names = FALSE)
  write.csv(delong_summary, csv_delong, row.names = FALSE)

  if (requireNamespace("openxlsx", quietly = TRUE)) {
    workbook_file <- file.path(output_dir, "subgroup_ROC_summary_and_DeLong.xlsx")
    wb <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(wb, "AUC_summary")
    openxlsx::addWorksheet(wb, "DeLong_tests")
    openxlsx::writeData(wb, "AUC_summary", auc_summary)
    openxlsx::writeData(wb, "DeLong_tests", delong_summary)
    openxlsx::saveWorkbook(wb, workbook_file, overwrite = TRUE)
  } else if (requireNamespace("writexl", quietly = TRUE)) {
    workbook_file <- file.path(output_dir, "subgroup_ROC_summary_and_DeLong.xlsx")
    writexl::write_xlsx(
      list(
        AUC_summary = auc_summary,
        DeLong_tests = delong_summary
      ),
      path = workbook_file
    )
  }
}

analysis_data <- prepare_analysis_data()
subgroup_specs <- build_subgroup_specs(analysis_data)
auc_results <- list()
delong_results <- list()

for (spec in subgroup_specs) {
  subgroup_data <- analysis_data[which(spec$rows %in% TRUE), , drop = FALSE]
  roc_result <- calc_rocs(subgroup_data)

  plot_subgroup_roc(
    roc_result = roc_result,
    title = spec$title,
    output_file = file.path(output_dir, spec$file)
  )

  auc_results[[length(auc_results) + 1]] <- make_auc_rows(
    roc_result,
    subgroup_variable = spec$variable,
    subgroup_label = spec$label
  )

  delong_results[[length(delong_results) + 1]] <- make_delong_rows(
    roc_result,
    subgroup_variable = spec$variable,
    subgroup_label = spec$label
  )
}

auc_summary <- bind_rows(auc_results)
delong_summary <- bind_rows(delong_results)
write_results(auc_summary, delong_summary)

message("Finished subgroup ROC analysis. Outputs saved to: ", output_dir)
