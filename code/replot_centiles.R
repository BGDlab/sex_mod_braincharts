#replot centile fans for the supplemental PDFs (see compile_supp_pdfs.R)
#one job per model: writes the same fan on a log-age and a linear-age x axis
#  <save_path>/<pheno>_<TRAIN|TEST>_log_plot.png
#  <save_path>/<pheno>_<TRAIN|TEST>_linear_plot.png
#all models are fit on logAge_days; the linear plots back-transform age (x_scale = 10^x) for display only
set.seed(99999)

#LOAD PACKAGES
library(data.table)
library(ggplot2)
library(dplyr)
library(gamlss)
library(gamlssTools)
library(ggnewscale)

base <- "/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/"
source(paste0(base, "code/gamlss_fit_funs.R")) #SEX_VAR, SEX_SPECIAL_TERM

#GET ARGS
args <- commandArgs(trailingOnly = TRUE)
print(args)
df <- droplevels(fread(args[1], stringsAsFactors = TRUE, na.strings = c("", '""'))) #path to csv
model <- readRDS(args[2]) #model to plot
traintest <- toupper(as.character(args[3])) #TRAIN or TEST
total <- as.logical(args[4])
split <- as.character(args[5])
save_path <- as.character(args[6])
sim_df_uniform <- readRDS(args[7]) #shared sim grid (data/v3_full_sim.rds)

stopifnot("traintest must be TRAIN or TEST" = traintest %in% c("TRAIN", "TEST"),
          "df has no sexEffect column (rerun lbcc_eda.Rmd)" = SEX_VAR %in% names(df))

model$call$data <- "df"
model$call$family <- model$family[[1]]

pheno <- model$mu.terms[[2]] %>% as.character()
pred_list <- list_predictors(model)
print(pred_list)

age_var <- "logAge_days"
stopifnot("replot is only set up for log-age models" = age_var %in% pred_list)

#SIM GRID: the shared uniform grid used for the sex-diff trajectories (data/v3_full_sim.rds, built in lbcc_eda.Rmd),
#so every pheno & split is drawn on the same covariate values: one df per sexMale level with sexEffect = 2*sexMale - 1,
#other numeric covariates (incl. the total-size var) at their full-sample mean and factors at their mode
stopifnot("sim_df_uniform's sexEffect doesn't match sexMale (rebuild v3_full_sim.rds with special_term = SEX_SPECIAL_TERM)" =
            all(vapply(sim_df_uniform, function(s) SEX_VAR %in% names(s) && all(s[[SEX_VAR]] == 2 * s$sexMale - 1), logical(1))))

#trim to this df's age range, as process_sex_diffs() does, so fans aren't extrapolated past the data
age_range <- range(df[[age_var]], na.rm = TRUE)
sim_df <- lapply(sim_df_uniform, function(s) s[s[[age_var]] >= age_range[1] & s[[age_var]] <= age_range[2], ])
print(paste("sim grid rows per sex after trimming to df age range:", paste(vapply(sim_df, nrow, integer(1)), collapse = ", ")))

total_var <- character(0)
if (isTRUE(total)){
  total_var <- intersect(c("TBV", "mean.CT", "total.SA"), pred_list)
  if (length(total_var) > 1){
    stop("multiple total vars in pred_list: ", paste(total_var, collapse = ", "))
  } else if (length(total_var) == 0){
    warning("total==TRUE but no known total var (TBV/mean.CT/total.SA) in pred_list")
  } else {
    stopifnot("total var missing from sim_df_uniform" = all(vapply(sim_df, function(s) total_var %in% names(s), logical(1))))
    total_val <- unique(unlist(lapply(sim_df, function(s) unique(s[[total_var]]))))
    stopifnot("total var should be held at one value in sim_df_uniform" = length(total_val) == 1)
    message("total==TRUE: ", total_var, " held at ", signif(total_val, 6), " (full-sample mean) in sim grid; mean in this df is ",
            signif(mean(df[[total_var]], na.rm = TRUE), 6))
  }
}

#POINTS: shown for uncorrected models only, with site & FreeSurfer version residualized
pt_show <- !isTRUE(total)
fs_terms <- grep("^fs_version", pred_list, value = TRUE)
resid_terms <- intersect(pred_list, c("study_site", fs_terms))
unhandled <- setdiff(pred_list, c(age_var, SEX_VAR, "sexMale", total_var, resid_terms))
if (length(unhandled) > 0){
  warning("predictors neither plotted nor residualized from points: ", paste(unhandled, collapse = ", "))
}
print(paste("residualizing from points:", paste(resid_terms, collapse = ", ")))

#TITLES
role <- if (traintest == "TRAIN") "Training" else "Testing"
title_text <- paste0(pheno, " ", role, " model, Split-Half ", split)
subtitle_text <- if (length(total_var) == 1) {
  paste0("Controlling for ", total_var)
} else {
  NULL
}

#AXIS OPTIONS: same log-age model, two displays
#linear axis as in reformat_x() (code/fig_specs.R): Birth + decades, no "Conception" tick, which sits
#on top of "Birth" on a 0-100 year scale (gamlssTools' "lifespan_fetal" draws both)
yrs <- seq(0, 100, by = 10)
linear_x <- scale_x_continuous(breaks = yrs * 365.25 + 280, labels = c("Birth", yrs[-1]))
axis_opts <- list(
  log    = list(x_axis = "log_lifespan_fetal", x_scale = NULL,                birth = log10(280), x_fmt = NULL),
  linear = list(x_axis = "custom",             x_scale = function(x) 10^x, birth = 280,        x_fmt = linear_x)
)

make_fan <- function(opt){
  make_centile_fan(gamlssModel = model,
                   df = df,
                   x_var = age_var,
                   color_var = "sexMale",
                   get_peaks = TRUE,
                   desiredCentiles = c(0.05, 0.25, 0.5, 0.75, 0.95),
                   show_points = pt_show,
                   sim_data_list = sim_df,
                   label_centiles = "legend",
                   point_color_manual = c('0' = "#F4A15BFF", '1' = "#8CB3D1FF"),
                   color_manual = c("0" = "#c05f0d", "1" = "#38688D"),
                   remove_point_effect = if (pt_show && length(resid_terms) > 0) resid_terms else NULL,
                   x_axis = opt$x_axis,
                   x_scale = opt$x_scale) +
    opt$x_fmt +
    theme_linedraw() +
    scale_color_manual(name = "Sex",
                       values = c('0' = "#c05f0d", '1' = "#38688D"),
                       labels = c("Female", "Male")) +
    guides(fill = "none",
           fill_ggnewscale_1 = "none", colour_ggnewscale_1 = "none") +
    geom_vline(xintercept = opt$birth, color = "gray20", linetype = "dashed") +
    labs(title = title_text,
         subtitle = subtitle_text,
         x = "Age (years)",
         y = pheno)
}

for (ax in names(axis_opts)){
  print(paste("plotting", ax, "age axis"))
  p <- make_fan(axis_opts[[ax]])
  fname <- file.path(save_path, paste0(pheno, "_", traintest, "_", ax, "_plot.png"))
  print(paste("saving plot to", fname))
  ggsave(filename = fname, plot = p, width = 8, height = 5, dpi = 300, bg = "white")
}
