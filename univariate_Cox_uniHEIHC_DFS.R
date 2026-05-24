library(readxl)
library(survival)

invisible(try(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"), silent = TRUE))
invisible(try(Sys.setlocale("LC_COLLATE", "en_US.UTF-8"), silent = TRUE))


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
out_dir <- file.path(project_dir, "outputs", "univariate_Cox_regression")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dat_raw <- build_analysis_dataset(project_dir)

required_cols <- c("DFS_time", "DFS_state", "uniHEIHC")
missing_cols <- setdiff(required_cols, names(dat_raw))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

dat <- dat_raw[, required_cols]
dat$DFS_time <- as.numeric(dat$DFS_time)
dat$DFS_state <- as.integer(dat$DFS_state)
dat$uniHEIHC <- as.numeric(dat$uniHEIHC)
dat <- dat[complete.cases(dat), ]

if (!all(dat$DFS_state %in% c(0L, 1L))) {
  stop("DFS_state must be coded as 0/1.")
}

cox_fit <- coxph(Surv(DFS_time, DFS_state) ~ uniHEIHC, data = dat)
cox_summary <- summary(cox_fit)

coef_value <- unname(coef(cox_fit)["uniHEIHC"])
se_value <- cox_summary$coefficients["uniHEIHC", "se(coef)"]
z_value <- cox_summary$coefficients["uniHEIHC", "z"]
p_value <- cox_summary$coefficients["uniHEIHC", "Pr(>|z|)"]

ci_log <- unname(confint(cox_fit)["uniHEIHC", ])
hr <- exp(coef_value)
ci <- exp(ci_log)
scale_01 <- 0.1
hr_01 <- exp(coef_value * scale_01)
ci_01 <- exp(ci_log * scale_01)
scale_001 <- 0.01
hr_001 <- exp(coef_value * scale_001)
ci_001 <- exp(ci_log * scale_001)

result <- data.frame(
  input_file = rep(input_file, 3),
  time_column = rep("DFS_time", 3),
  event_column = rep("DFS_state", 3),
  variable = rep("uniHEIHC", 3),
  analysis = c(
    "Per 1.0 increase in uniHEIHC",
    "Per 0.1 increase in uniHEIHC",
    "Per 0.01 increase in uniHEIHC"
  ),
  n = rep(nrow(dat), 3),
  events = rep(sum(dat$DFS_state == 1L), 3),
  HR = c(hr, hr_01, hr_001),
  CI_lower_95 = c(ci[1], ci_01[1], ci_001[1]),
  CI_upper_95 = c(ci[2], ci_01[2], ci_001[2]),
  p_value = rep(p_value, 3),
  beta = rep(coef_value, 3),
  se = rep(se_value, 3),
  z = rep(z_value, 3),
  stringsAsFactors = FALSE
)

ph_test <- cox.zph(cox_fit)
ph_result <- data.frame(
  term = rownames(ph_test$table),
  chisq = ph_test$table[, "chisq"],
  df = ph_test$table[, "df"],
  p_value = ph_test$table[, "p"],
  row.names = NULL
)

write.csv(
  result,
  file.path(out_dir, "univariate_Cox_uniHEIHC_DFS_results.csv"),
  row.names = FALSE
)
write.csv(
  ph_result,
  file.path(out_dir, "univariate_Cox_uniHEIHC_DFS_PH_test.csv"),
  row.names = FALSE
)

sink(file.path(out_dir, "univariate_Cox_uniHEIHC_DFS_summary.txt"))
cat("Univariate Cox regression: DFS ~ uniHEIHC\n")
cat("Input file:", input_file, "\n")
cat("Complete cases:", nrow(dat), "\n")
cat("DFS events:", sum(dat$DFS_state == 1L), "\n")
cat("Censoring:", sum(dat$DFS_state == 0L), "\n\n")
print(cox_summary)
cat("\nFormatted results:\n")
print(result, row.names = FALSE)
cat("\nProportional hazards assumption test:\n")
print(ph_test)
sink()

print(result)
