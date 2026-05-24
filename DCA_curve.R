# Decision curve analysis by cohort.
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
output_dir <- file.path(project_dir, "outputs", "DCA_curve")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

library(rmda)

model_lwd <- 4.5
axis_lwd <- 2
reference_lwd <- 2.5
legend_border_lwd <- 2
font_pointsize <- 14

set_plot_par <- function() {
  # rmda::plot_decision_curve() uses par("lwd") for the ticked axes and
  # the built-in legend border, so these two line widths must match here.
  stopifnot(axis_lwd == legend_border_lwd)
  par(lwd = axis_lwd)
}

data <- build_analysis_dataset(project_dir)
train_data <- subset(data, group == "Train")
internal_data <- subset(data, group == "Internal Validation")
external_data <- subset(data, group == "External Validation")


##########正式进入DCA环节
train_clinical_score <- decision_curve(ER_true_label~Clinical , data = train_data , 
               family = binomial(link ='logit'), 
               thresholds = seq(0, 1, by = 0.01), confidence.intervals = 0.95,
               study.design = 'case-control',
               bootstraps = 10)
train_HE_score <- decision_curve(ER_true_label~HE , data = train_data , 
                                         family = binomial(link ='logit'), 
                                         thresholds = seq(0, 1, by = 0.01), confidence.intervals = 0.95,
                                         study.design = 'case-control',
                                         bootstraps = 10)
train_IHC_score <- decision_curve(ER_true_label~IHC , data = train_data , 
                                         family = binomial(link ='logit'), 
                                         thresholds = seq(0, 1, by = 0.01), confidence.intervals = 0.95,
                                         study.design = 'case-control',
                                         bootstraps = 10)
train_HEIHC_score <- decision_curve(ER_true_label~uniHEIHC , data = train_data , 
                                  family = binomial(link ='logit'), 
                                  thresholds = seq(0, 1, by = 0.01), confidence.intervals = 0.95,
                                  study.design = 'case-control',
                                  bootstraps = 10)
#把4个score画在一张图里
pdf(file.path(output_dir, "train_decision_curve_plot.pdf"), width = 8, height = 8, family = "sans", pointsize = font_pointsize)
set_plot_par()
plot_decision_curve(list(train_clinical_score,train_HE_score,train_IHC_score,train_HEIHC_score),
                    curve.names = c("Clinical","HE","Ki-67","HE+Ki-67"),
                    col = c("#E69F00","#5e65e6","#418e8d","#fc0000"),
                    confidence.intervals = FALSE,
                    legend.position = "topright",
                    cost.benefit.axis = FALSE,
                    lwd = c(rep(model_lwd, 4), reference_lwd, reference_lwd)
                    )
dev.off()



##########内部验证
internal_clinical_score <- decision_curve(ER_true_label~Clinical , data = internal_data , 
                                       family = binomial(link ='logit'), 
                                       thresholds = seq(0, 1, by = 0.01), confidence.intervals = 0.95,
                                       study.design = 'case-control',
                                       bootstraps = 10)
internal_HE_score <- decision_curve(ER_true_label~HE , data = internal_data , 
                                 family = binomial(link ='logit'), 
                                 thresholds = seq(0, 1, by = 0.01), confidence.intervals = 0.95,
                                 study.design = 'case-control',
                                 bootstraps = 10)
internal_IHC_score <- decision_curve(ER_true_label~IHC , data = internal_data , 
                                  family = binomial(link ='logit'), 
                                  thresholds = seq(0, 1, by = 0.01), confidence.intervals = 0.95,
                                  study.design = 'case-control',
                                  bootstraps = 10)
internal_HEIHC_score <- decision_curve(ER_true_label~uniHEIHC , data = internal_data , 
                                    family = binomial(link ='logit'), 
                                    thresholds = seq(0, 1, by = 0.01), confidence.intervals = 0.95,
                                    study.design = 'case-control',
                                    bootstraps = 10)

pdf(file.path(output_dir, "internal_decision_curve_plot.pdf"), width = 8, height = 8, family = "sans", pointsize = font_pointsize)
set_plot_par()
plot_decision_curve(list(internal_clinical_score,internal_HE_score,internal_IHC_score,internal_HEIHC_score),
                    curve.names = c("Clinical","HE","Ki-67","HE+Ki-67"),
                    col = c("#E69F00","#5e65e6","#418e8d","#fc0000"),
                    confidence.intervals = FALSE,
                    legend.position = "topright",
                    cost.benefit.axis = FALSE,
                    lwd = c(rep(model_lwd, 4), reference_lwd, reference_lwd)
)
dev.off()





##########外部验证
external_clinical_score <- decision_curve(ER_true_label~Clinical , data = external_data , 
                                          family = binomial(link ='logit'), 
                                          thresholds = seq(0, 1, by = 0.01), confidence.intervals = 0.95,
                                          study.design = 'case-control',
                                          bootstraps = 10)
external_HE_score <- decision_curve(ER_true_label~HE , data = external_data , 
                                    family = binomial(link ='logit'), 
                                    thresholds = seq(0, 1, by = 0.01), confidence.intervals = 0.95,
                                    study.design = 'case-control',
                                    bootstraps = 10)
external_IHC_score <- decision_curve(ER_true_label~IHC , data = external_data , 
                                     family = binomial(link ='logit'), 
                                     thresholds = seq(0, 1, by = 0.01), confidence.intervals = 0.95,
                                     study.design = 'case-control',
                                     bootstraps = 10)
external_HEIHC_score <- decision_curve(ER_true_label~uniHEIHC , data = external_data , 
                                       family = binomial(link ='logit'), 
                                       thresholds = seq(0, 1, by = 0.01), confidence.intervals = 0.95,
                                       study.design = 'case-control',
                                       bootstraps = 10)

pdf(file.path(output_dir, "external_decision_curve_plot.pdf"), width = 8, height = 8, family = "sans", pointsize = font_pointsize)
set_plot_par()
plot_decision_curve(list(external_clinical_score,external_HE_score,external_IHC_score,external_HEIHC_score),
                    curve.names = c("Clinical","HE","Ki-67","HE+Ki-67"),
                    col = c("#E69F00","#5e65e6","#418e8d","#fc0000"),
                    confidence.intervals = FALSE,
                    legend.position = "topright",
                    cost.benefit.axis = FALSE,
                    lwd = c(rep(model_lwd, 4), reference_lwd, reference_lwd)
)
dev.off()
