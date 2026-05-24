# Cohort ROC analysis for Clinical, uniHE, uniIHC, and uniHEIHC models.
#
# true_label: 0 = negative, 1 = positive
# Higher label_1 means higher risk.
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

input_file <- file.path(data_dir, "model_output.xlsx")
output_dir <- file.path(project_dir, "outputs", "ROC")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

models <- list(
  list(name = "Clinical", legend = "Clinical", sheet = "clinical", color = "#E69F00"),
  list(name = "uniHE", legend = "HE", sheet = "uniHE", color = "#5e65e6"),
  list(name = "uniIHC", legend = "Ki-67", sheet = "uniIHC", color = "#418e8d"),
  list(name = "uniHEIHC", legend = "HE + Ki-67", sheet = "uniHEIHC", color = "#fc0000")
)

cohorts <- list(
  list(name = "Training", title = "Train Cohort", output = "ROC_train.pdf", model_group = "train", clinical_group = "Train"),
  list(name = "Internal Validation", title = "Internal Validation Cohort", output = "ROC_internal_validation.pdf", model_group = "internal", clinical_group = "Internal Validation"),
  list(name = "External Validation", title = "External Validation Cohort", output = "ROC_external_validation.pdf", model_group = "external", clinical_group = "External Validation")
)

format_auc <- function(x) {
  sprintf("%.3f", as.numeric(x))
}

normalize_true_label <- function(x) {
  label <- as.integer(as.character(x))
  if (any(!label %in% c(0L, 1L), na.rm = TRUE)) {
    stop("true_label must be coded as 0 = negative and 1 = positive.")
  }
  label
}

read_model_data <- function(model, cohort) {
  dat <- read_excel(input_file, sheet = model$sheet)
  group_value <- if (model$sheet == "clinical") cohort$clinical_group else cohort$model_group
  dat <- dat[dat$group == group_value, , drop = FALSE]

  required_cols <- c("SampleID", "true_label", "label_1")
  missing_cols <- setdiff(required_cols, names(dat))
  if (length(missing_cols) > 0) {
    stop(
      "Missing columns in sheet ",
      model$sheet,
      ": ",
      paste(missing_cols, collapse = ", ")
    )
  }

  data.frame(
    SampleID = trimws(as.character(dat$SampleID)),
    label = normalize_true_label(dat$true_label),
    score = as.numeric(dat$label_1),
    stringsAsFactors = FALSE
  )
}

calc_roc <- function(model_data) {
  keep <- !is.na(model_data$label) & !is.na(model_data$score)
  label <- model_data$label[keep]
  score <- model_data$score[keep]

  n_event <- sum(label == 1L)
  n_nonevent <- sum(label == 0L)
  if (n_event == 0 || n_nonevent == 0) {
    stop("ROC requires at least one event and one non-event sample.")
  }

  roc_curve <- roc(
    response = label,
    predictor = score,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )

  list(
    roc = roc_curve,
    n = length(label),
    event = n_event,
    non_event = n_nonevent
  )
}

plot_cohort <- function(cohort) {
  roc_results <- list()
  summary_rows <- list()

  for (model in models) {
    model_data <- read_model_data(model, cohort)
    roc_result <- calc_roc(model_data)
    roc_results[[model$name]] <- roc_result

    ci <- ci.auc(roc_result$roc, method = "delong")
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      cohort = cohort$name,
      model = model$name,
      legend = model$legend,
      n = roc_result$n,
      event = roc_result$event,
      non_event = roc_result$non_event,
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
  }

  output_path <- file.path(output_dir, cohort$output)
  pdf(output_path, width = 7.75, height = 8, family = "sans", pointsize = 8)
  on.exit(dev.off(), add = TRUE)

  first_model <- models[[1]]
  plot(
    roc_results[[first_model$name]]$roc,
    main = cohort$title,
    cex.main = 3,
    legacy.axes = TRUE,
    xlab = "1 - Specificity",
    cex.lab = 2.5,
    ylab = "Sensitivity",
    col = first_model$color,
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

  for (model in models[-1]) {
    plot(
      roc_results[[model$name]]$roc,
      add = TRUE,
      col = model$color,
      lwd = 4.5
    )
  }

  legend_labels <- vapply(
    models,
    function(model) {
      paste0(model$legend, " AUC = ", format_auc(auc(roc_results[[model$name]]$roc)))
    },
    character(1)
  )

  legend(
    x = 0.65,
    y = 0.25,
    legend = legend_labels,
    col = vapply(models, function(model) model$color, character(1)),
    lty = 1,
    lwd = 4.5,
    cex = 2.5,
    box.lty = 0,
    bg = rgb(1, 1, 1, 0.8),
    x.intersp = 0.8,
    y.intersp = 1.1,
    text.width = 0.38
  )

  do.call(rbind, summary_rows)
}

summary_df <- do.call(rbind, lapply(cohorts, plot_cohort))
summary_path <- file.path(output_dir, "ROC_cohort_AUC_summary.csv")
write.csv(summary_df, summary_path, row.names = FALSE)

print(summary_df)
message("Saved cohort ROC PDFs to: ", output_dir)
message("Saved summary to: ", summary_path)
