#Fit GAMLSS models to select from on CV samples

#LOAD PACKAGES
library(data.table)
library(dplyr)
library(gamlss)
library(gamlssTools)
library(ggnewscale)

base <- "/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/"
source(paste0(base, "code/gamlss_fit_funs.R"))
options(warn = 1)

#GET ARGS
#same config format as fit_cv_mods_test.R (test csv, training model, save path, total, sim grid), plus the training
#split's csv (config_cv_mods_stratified.sh; optional - default swaps the test csv's split letter)
args <- commandArgs(trailingOnly = TRUE)
print(args)
df_full <- droplevels(fread(args[1], stringsAsFactors = TRUE, na.strings = c("", '""'))) #test split csv; drop unused factor levels
base_mod <- readRDS(args[2]) # train mod (both sexes, fit on the training split)
save_path <- as.character(args[3])
total <- as.logical(args[4])
sim_df_uniform <- readRDS(args[5])

train_split <- sub(".*cv_sample_([AB])_train.*", "\\1", args[2])
test_split <- sub(".*cv_sample_([AB])_dfs.*", "\\1", args[1])
stopifnot("can't read the train/test split from the input paths" = all(c(train_split, test_split) %in% c("A", "B")),
          "training model and test csv come from the same split" = train_split != test_split)
train_csv <- if (length(args) >= 6) args[6] else sub("cv_sample_[AB]_dfs", paste0("cv_sample_", train_split, "_dfs"), args[1])
stopifnot("training csv not found" = file.exists(train_csv),
          "training csv isn't from the training model's split" = grepl(paste0("cv_sample_", train_split, "_dfs"), train_csv),
          "save path isn't the test split's test dir" = grepl(paste0("cv_sample_", test_split, "_test"), save_path))
print(paste("train split:", train_split, "| test split:", test_split))
print(paste("training split csv:", train_csv))
df_train <- droplevels(fread(train_csv, stringsAsFactors = TRUE, na.strings = c("", '""')))

filename_no_ext <- sub("\\.[^.]*$", "", basename(args[2]))
filename <- sub("_(BestMod|mod)$", "_test", filename_no_ext) #BestMod or runner-up (_mod) training models
stopifnot(filename != filename_no_ext)
base_mod$call$data <- "df"
base_mod$call$family <- base_mod$family[[1]]

#make sure no hard-coded lambdas
stopifnot("training model has fixed lambdas" =
            !any(grepl("lambda\\s*=", c(deparse1(base_mod$mu.formula), deparse1(base_mod$sigma.formula),
                                        deparse1(base_mod$nu.formula)))))

#split by sex (dropping sites without that sex from random(study_site))
split_sex <- function(d){
  list(m = droplevels(filter(d, sexEffect == 1)),
       f = droplevels(filter(d, sexEffect == -1)))
} 
train_sex <- split_sex(df_train)
test_sex <- split_sex(df_full)
df_m <- test_sex$m
df_f <- test_sex$f
rm(df_train)

for (s in c("m", "f")) {
  print(paste0("N ", s, ": train = ", nrow(train_sex[[s]]), ", test = ", nrow(test_sex[[s]])))
}

#fit (or load) one sex's model on `d`
fit_strat <- function(file, d, og_mod, ...) {
  mod <- load_saved_mod(file)
  if (is.null(mod)) {
    assign("df", d, envir = globalenv())
    mod <- gamlss_lambda_rep(og_mod, n.cyc=1800, ...)
    if (is.null(mod)) stop("model fitting failed: ", basename(file))
    print(paste("saving to", file))
    saveRDS(mod, file=file)
  }
  mod$call$data <- "df"
  mod$call$family <- mod$family[[1]]
  mod
}

#STEP 1: TRAINING SPLIT - drop the sex terms (pvc + sexEffect)
train_dir <- dirname(args[2])
train_mods <- list()
for (s in c("m", "f")) {
  train_mods[[s]] <- fit_strat(file.path(train_dir, paste0(filename_no_ext, "_", s, "_strat_train.rds")),
                               train_sex[[s]], base_mod, null_mod="allSex", keep_lambdas=FALSE)
}

#STEP 2: TEST SPLIT - refit each sex's training model with its lambdas fixed, as fit_cv_mods_test.R does
test_mods <- list()
for (s in c("m", "f")) {
  test_mods[[s]] <- fit_strat(paste0(save_path, "/model_objs/", filename, "_", s, "_strat_mod.rds"),
                              test_sex[[s]], train_mods[[s]], null_mod="false", keep_lambdas=TRUE)

  #lambdas should carry over unchanged
  print(paste0(s, " lambdas (train, then test):"))
  for (p in c("mu", "sigma", "nu")) {
    l_train <- train_mods[[s]][[paste0(p, ".lambda")]]
    l_test <- test_mods[[s]][[paste0(p, ".lambda")]]
    print(l_train)
    print(l_test)
    if (!is.null(l_train)) stopifnot(abs(l_train - l_test) < 0.01)
  }
}
m_mod <- test_mods$m
f_mod <- test_mods$f
if (exists("df", envir = globalenv(), inherits = FALSE)) rm(df, envir = globalenv())

#CENTILES CDF
df_full <- df_full %>%
  mutate(age_yrs=(un_log(logAge_days)-280)/365.25,
         sex = ifelse(sexMale==0, "Female", "Male")) %>%
  mutate(age_grp = case_when(
    age_yrs <= 3 ~ "3 and younger",
    age_yrs > 3 & age_yrs <= 10 ~ "3 - 10",
    age_yrs > 10 & age_yrs <= 20 ~ "10 - 20",
    age_yrs > 20 & age_yrs <= 40 ~ "20 - 40",
    age_yrs > 40 & age_yrs <= 60 ~ "40 - 60",
    age_yrs > 60 & age_yrs <= 80 ~ "60 - 80",
    age_yrs > 80 ~ "80 and older"
  ))

#centiles
results_m <- cent_cdf(m_mod, df_full[sex=="Male",], plot=FALSE, group=c("sex", "age_grp"))
results_m$model <- "male_stratified"
results_f <- cent_cdf(f_mod, df_full[sex=="Female",], plot=FALSE, group=c("sex", "age_grp"))
results_f$model <- "female_stratified"

#centiles
results_df <- rbind(results_m, results_f)
fwrite(results_df, file=paste0(save_path, "/cent_csvs/", filename, "_stratified_centiles.csv"))

#PLOT TOGETHER
#load age-by-sex test mod for comparison
file_full <- paste0(save_path, "/model_objs/", filename, "_full_mod.rds")
full_mod <- load_saved_mod(file_full)

# shared fitted range of both models (use the fit data for each model)
x_lims <- c(max(min(df_m$logAge_days), min(df_f$logAge_days)),
            min(max(df_m$logAge_days), max(df_f$logAge_days)))
sim_df_trim <- lapply(sim_df_uniform, function(d)
  d[d$logAge_days >= x_lims[1] & d$logAge_days <= x_lims[2], ])

assignInNamespace(".rebuild_tol", 1e-8, "gamlssTools")
m_fan_plot <- compare_centile_fans(full_mod, m_mod, 
                                   df_m, "logAge_days",
                                    facet_var = "sexMale",
                                   show_points = FALSE,
                                    model_names = c("Sex-Moderated", "Sex-Stratified"),
                                    sim_grid_list = sim_df_trim["1"])
f_fan_plot <- compare_centile_fans(full_mod, f_mod, 
                                   df_f, "logAge_days",
                                   facet_var = "sexMale",
                                   show_points = FALSE,
                                   model_names = c("Sex-Moderated", "Sex-Stratified"),
                                   sim_grid_list = sim_df_trim["0"])

saveRDS(m_fan_plot, paste0(save_path, "/centile_plots/", filename, "_m_comp.rds"))
saveRDS(f_fan_plot, paste0(save_path, "/centile_plots/", filename, "_f_comp.rds"))

#save pngs
pheno <- as.character(base_mod$mu.terms[[2]])
title_base <- paste0(pheno, if (isTRUE(total)) ", controlling for total brain size" else "", " in Split-Half ", test_split)
for (s in c("m", "f")) {
  fan <- if (s == "m") m_fan_plot else f_fan_plot
  fan <- fan + labs(title = title_base,
                    subtitle = paste0("Sex-Moderated vs. Sex-Stratified: ", if (s == "m") "Male" else "Female"))
  ggsave(paste0(save_path, "/centile_plots/", filename, "_", s, "_comp.png"), fan,
         width = 6, height = 4, dpi = 300, bg = "white")
}
print("SUCCESS")
