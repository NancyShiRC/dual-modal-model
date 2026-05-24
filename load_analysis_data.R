library(readxl)
library(dplyr)

normalize_sample_id <- function(x) {
  trimws(as.character(x))
}

normalize_group_label <- function(x) {
  dplyr::recode(
    as.character(x),
    "train" = "Train",
    "internal" = "Internal Validation",
    "external" = "External Validation",
    .default = as.character(x)
  )
}

normalize_event_label <- function(x) {
  dplyr::case_when(
    x %in% c(1, "1", "Present", "present", "Yes", "yes", TRUE) ~ 1L,
    x %in% c(0, "0", "Absent", "absent", "No", "no", FALSE) ~ 0L,
    TRUE ~ NA_integer_
  )
}

read_model_score <- function(model_output_file, sheet_name, score_name, label_name = NULL) {
  dat <- readxl::read_excel(model_output_file, sheet = sheet_name)
  required_cols <- c("SampleID", "label_1")
  missing_cols <- setdiff(required_cols, names(dat))
  if (length(missing_cols) > 0) {
    stop("Missing columns in model_output.xlsx sheet ", sheet_name, ": ", paste(missing_cols, collapse = ", "))
  }

  out <- dat %>%
    transmute(
      ID = normalize_sample_id(.data$SampleID),
      !!score_name := as.numeric(.data$label_1)
    )

  if (!is.null(label_name)) {
    out[[label_name]] <- as.integer(out[[score_name]] >= 0.5)
  }
  out
}

build_analysis_dataset <- function(project_dir = getwd()) {
  data_dir <- file.path(project_dir, "rawdata")
  model_output_file <- file.path(data_dir, "model_output.xlsx")
  baseline_file <- file.path(data_dir, "baseline.xlsx")

  baseline <- readxl::read_excel(baseline_file, sheet = 1) %>%
    mutate(
      ID = normalize_sample_id(.data$ID),
      group = normalize_group_label(.data$group),
      ER_true_label = normalize_event_label(.data$ER_true_label),
      DFS_state = ER_true_label,
      SEX = dplyr::case_when(
        .data$Sex %in% c("Male", "M", "1", 1) ~ 1L,
        .data$Sex %in% c("Female", "F", "2", 2) ~ 2L,
        TRUE ~ NA_integer_
      ),
      Age = as.numeric(.data$Age),
      `Age>=60` = as.integer(Age >= 60),
      T_stage_subgroup = ifelse(.data$T_stage == "T4", "T4", "T2 or T3"),
      N = .data$N_stage,
      N_stage_subgroup = ifelse(.data$N_stage == "N0", "N0", "N1 or N2"),
      DFS_time = as.numeric(.data$DFS_time),
      vascularthrombosis = normalize_event_label(.data[["Venous emboli and/or lymphatic invasion"]]),
      nerveinvasion = normalize_event_label(.data[["Perineural invasion"]]),
      TNM_stage = dplyr::recode(as.character(.data$TNM_stage), "Ⅱ" = "2", "Ⅲ" = "3", .default = as.character(.data$TNM_stage)),
      TNM_stage = as.integer(TNM_stage),
      `2期有T4或invasion` = dplyr::case_when(
        TNM_stage == 2 & (.data$T_stage == "T4" | vascularthrombosis == 1L | nerveinvasion == 1L) ~ 1L,
        TNM_stage == 2 ~ 0L,
        TRUE ~ NA_integer_
      )
    )

  score_tables <- list(
    read_model_score(model_output_file, "clinical", "Clinical", "Clinical_label"),
    read_model_score(model_output_file, "uniHE", "HE", "HE_label"),
    read_model_score(model_output_file, "uniIHC", "IHC", "IHC_label"),
    read_model_score(model_output_file, "uniHEIHC", "uniHEIHC", "HEIHC_label")
  )

  scores <- Reduce(function(x, y) dplyr::full_join(x, y, by = "ID"), score_tables)

  baseline %>%
    inner_join(scores, by = "ID") %>%
    select(
      ID, group, ER_true_label,
      Clinical, Clinical_label, HE, HE_label, IHC, IHC_label, uniHEIHC, HEIHC_label,
      SEX, Age, `Age>=60`, T_stage, T_stage_subgroup, N, N_stage_subgroup,
      DFS_time, DFS_state, vascularthrombosis, nerveinvasion, TNM_stage, `2期有T4或invasion`,
      everything()
    )
}
