# Baseline clinic-pathological characteristic analysis for Table 1.
# Statistical rules: median (IQR) for continuous variables；
# Kruskal-Wallis for Age/Ki-67, Fisher exact test for T stage,
# and chi-square tests for the remaining categorical variables.

options(stringsAsFactors = FALSE)

try_set_locale <- function() {
  candidates <- c("en_US.UTF-8", "C.UTF-8", "UTF-8")
  for (loc in candidates) {
    ok <- try(Sys.setlocale("LC_CTYPE", loc), silent = TRUE)
    if (!inherits(ok, "try-error") && !is.na(ok)) return(invisible(ok))
  }
  invisible(NULL)
}

try_set_locale()

suppressPackageStartupMessages({
  library(readxl)
})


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

input_file <- file.path(data_dir, "baseline.xlsx")
output_dir <- file.path(project_dir, "outputs", "clinical_pathological")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

data <- read_excel(input_file, sheet = "Sheet1")
data <- as.data.frame(data, check.names = FALSE)

required_cols <- c(
  "ID", "group", "ER_true_label", "Sex", "Age", "T_stage", "N_stage",
  "Venous emboli and/or lymphatic invasion", "Perineural invasion",
  "TNM_stage", "Ki67"
)
missing_cols <- setdiff(required_cols, names(data))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

group_levels <- c("train", "internal", "external")
group_labels <- c("Training", "Internal Validation", "External Validation")
data$group <- factor(data$group, levels = group_levels, labels = group_labels)

if (any(is.na(data$group))) {
  stop("Unrecognized group values found in input data.")
}

fmt_num <- function(x, digits = 0) {
  if (is.na(x)) return("")
  if (digits == 0) {
    return(format(round(x), trim = TRUE, scientific = FALSE))
  }
  format(round(x, digits), nsmall = digits, trim = TRUE, scientific = FALSE)
}

fmt_p <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

fmt_count_pct <- function(n, denom) {
  sprintf("%d (%.1f%%)", n, 100 * n / denom)
}

fmt_continuous <- function(x, digits = 0, percent = FALSE) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("")
  if (percent) x <- x * 100
  q <- as.numeric(quantile(x, probs = c(0.25, 0.75), type = 2, names = FALSE))
  out <- sprintf(
    "%s (%s, %s)",
    fmt_num(median(x), digits),
    fmt_num(q[1], digits),
    fmt_num(q[2], digits)
  )
  if (percent) {
    out <- sprintf(
      "%s%% (%s%%, %s%%)",
      fmt_num(median(x), digits),
      fmt_num(q[1], digits),
      fmt_num(q[2], digits)
    )
  }
  out
}

group_ns <- table(data$group)
group_col_names <- sprintf("%s | N = %d", names(group_ns), as.integer(group_ns))

empty_row <- function(characteristic, p_value = "") {
  row <- as.list(c(characteristic, rep("", length(group_labels)), p_value))
  names(row) <- c("Characteristic", group_col_names, "p-value")
  as.data.frame(row, check.names = FALSE)
}

value_row <- function(characteristic, values, p_value = "") {
  row <- as.list(c(characteristic, values, p_value))
  names(row) <- c("Characteristic", group_col_names, "p-value")
  as.data.frame(row, check.names = FALSE)
}

continuous_values <- function(var, digits = 0, percent = FALSE) {
  vapply(group_labels, function(g) {
    fmt_continuous(data[data$group == g, var], digits = digits, percent = percent)
  }, character(1))
}

category_values <- function(var, level) {
  vapply(group_labels, function(g) {
    idx <- data$group == g
    n <- sum(data[idx, var] == level, na.rm = TRUE)
    denom <- sum(!is.na(data[idx, var]))
    fmt_count_pct(n, denom)
  }, character(1))
}

categorical_block <- function(title, var, levels, p_value) {
  rows <- list(empty_row(title, fmt_p(p_value)))
  for (level in levels) {
    rows[[length(rows) + 1]] <- value_row(level, category_values(var, level))
  }
  do.call(rbind, rows)
}

p_age <- kruskal.test(Age ~ group, data = data)$p.value
p_ki67 <- kruskal.test(Ki67 ~ group, data = data)$p.value
p_t_stage <- fisher.test(table(data$T_stage, data$group))$p.value

chisq_p <- function(var) {
  suppressWarnings(chisq.test(table(data[[var]], data$group), correct = FALSE)$p.value)
}

p_values <- data.frame(
  Characteristic = c(
    "Age", "Sex", "T stage", "N stage", "TNM stage",
    "Venous emboli and/or lymphatic invasion", "Perineural invasion",
    "Ki-67 protein expression", "ER"
  ),
  Test = c(
    "Kruskal-Wallis test", "Chi-square test", "Fisher's exact test",
    "Chi-square test", "Chi-square test", "Chi-square test",
    "Chi-square test", "Kruskal-Wallis test", "Chi-square test"
  ),
  Raw_p_value = c(
    p_age, chisq_p("Sex"), p_t_stage, chisq_p("N_stage"),
    chisq_p("TNM_stage"), chisq_p("Venous emboli and/or lymphatic invasion"),
    chisq_p("Perineural invasion"), p_ki67, chisq_p("ER_true_label")
  )
)
p_values$Formatted_p_value <- vapply(p_values$Raw_p_value, fmt_p, character(1))

baseline_table <- do.call(rbind, list(
  empty_row("Age"),
  value_row("median (IQR)", continuous_values("Age"), fmt_p(p_age)),
  categorical_block("Sex", "Sex", c("Male", "Female"), chisq_p("Sex")),
  categorical_block("T stage", "T_stage", c("T2", "T3", "T4"), p_t_stage),
  categorical_block("N stage", "N_stage", c("N0", "N1", "N2"), chisq_p("N_stage")),
  categorical_block("TNM stage", "TNM_stage", c("Ⅱ", "Ⅲ"), chisq_p("TNM_stage")),
  categorical_block(
    "Venous emboli and/or lymphatic invasion",
    "Venous emboli and/or lymphatic invasion",
    c("Absent", "Present"),
    chisq_p("Venous emboli and/or lymphatic invasion")
  ),
  categorical_block(
    "Perineural invasion",
    "Perineural invasion",
    c("Absent", "Present"),
    chisq_p("Perineural invasion")
  ),
  value_row(
    "Ki-67 protein expression | median (IQR)",
    continuous_values("Ki67", percent = TRUE),
    fmt_p(p_ki67)
  ),
  categorical_block("ER", "ER_true_label", c("Absent", "Present"), chisq_p("ER_true_label"))
))

write.csv(
  baseline_table,
  file.path(output_dir, "baseline_characteristics_table.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  p_values,
  file.path(output_dir, "baseline_p_values.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  data.frame(
    Cohort = names(group_ns),
    N = as.integer(group_ns),
    row.names = NULL
  ),
  file.path(output_dir, "cohort_counts.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

make_markdown_table <- function(df) {
  header <- paste0("| ", paste(names(df), collapse = " | "), " |")
  sep <- paste0("| ", paste(rep("---", ncol(df)), collapse = " | "), " |")
  body <- apply(df, 1, function(row) paste0("| ", paste(row, collapse = " | "), " |"))
  paste(c(header, sep, body), collapse = "\n")
}

method_text <- c(
  "# Baseline clinic-pathological analysis",
  "",
  "Source data: rawdata/baseline.xlsx, Sheet1.",
  "",
  "Rules matched to main_body-0519 Table 1:",
  "- Continuous variables are summarized as median (IQR).",
  "- Age and Ki-67 protein expression p values are from the Kruskal-Wallis test.",
  "- T stage p value is from Fisher's exact test.",
  "- All other categorical variables use the chi-square test without Yates correction.",
  "- All p values are two-sided; p < 0.05 is considered statistically significant.",
  "",
  make_markdown_table(baseline_table)
)

writeLines(method_text, file.path(output_dir, "baseline_characteristics_table.md"), useBytes = TRUE)

sink(file.path(output_dir, "session_info.txt"))
cat("Input file:", input_file, "\n")
cat("Output directory:", output_dir, "\n")
cat("Generated at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")
print(sessionInfo())
sink()

cat("Baseline clinic-pathological analysis completed.\n")
cat("Outputs written to:", output_dir, "\n")
