#Fit GAMLSS models to select from on CV samples

#LOAD PACKAGES
library(data.table)
library(dplyr)
library(gamlss)
library(gamlssTools)
library(ggnewscale)

base <- "/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/"
source(paste0(base, "code/gamlss_fit_funs.R"))
#source(paste0(base, "code/sex_diff_funs.R"))
options(warn = 1)

args <- c("/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/data/cv_sample_B_dfs/sGMV_totalFALSE_logAgeTRUE.csv",	
         "/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/cv_sample_A_train/global_vols_totalFALSE_logAgeTRUE_pbmods/model_objs/sGMV_mu_pbAge_BCTo_mod.rds",	
         "/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/cv_sample_B_test_runnerup/global_vols_totalFALSE_logAgeTRUE_pbmods", 
         "FALSE",	
         "/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/data/v3_full_sim.rds")

#GET ARGS
args <- commandArgs(trailingOnly = TRUE)
print(args)
df_full <- droplevels(fread(args[1], stringsAsFactors = TRUE, na.strings = c("", '""'))) #path to csv; drop unused factor levels
base_mod <- readRDS(args[2]) # train mod
save_path <- as.character(args[3])
total <- as.logical(args[4])
sim_df_uniform <- readRDS(args[5])

filename_no_ext <- sub("\\.[^.]*$", "", basename(args[2]))
filename <- sub("_(BestMod|mod)$", "_test", filename_no_ext) #BestMod or runner-up (_mod) training models
stopifnot(filename != filename_no_ext)
base_mod$call$data <- "df"
base_mod$call$family <- base_mod$family[[1]]

#split df
df_m <- df_full %>% filter(sexEffect==1)
df_f <- df_full %>% filter(sexEffect==-1)

print(paste("N male =", nrow(df_m)))
print(paste("N female =", nrow(df_f)))

#fit models
df <- df_m
m_mod <- gamlss_lambda_rep(base_mod, null_mod="allSex", n.cyc=1800)

rm(df)
df <- df_f
f_mod <- gamlss_lambda_rep(base_mod, null_mod="allSex", n.cyc=1800)

#if model doesn't fit, fail
if (is.null(m_mod) | is.null(f_mod)) {
  message("model fitting failed")
  stop("model fitting failed in one or both sexes")
}
print (paste("saving"))
file_m <- paste0(save_path, "/model_objs/", filename, "_m_strat_mod.rds")
file_f <- paste0(save_path, "/model_objs/", filename, "_f_strat_mod.rds")
saveRDS(m_mod, file=file_m)
saveRDS(f_mod, file=file_f)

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
                                   show_points = TRUE,
                                    model_names = c("Sex-Moderated", "Sex-Stratified"),
                                    sim_grid_list = sim_df_trim["1"])
f_fan_plot <- compare_centile_fans(full_mod, f_mod, 
                                   df_f, "logAge_days",
                                   facet_var = "sexMale",
                                   show_points = TRUE,
                                   model_names = c("Sex-Moderated", "Sex-Stratified"),
                                   sim_grid_list = sim_df_trim["0"])

saveRDS(m_fan_plot, paste0(save_path, "/centile_plots/", filename, "_m_comp.rds"))
saveRDS(f_fan_plot, paste0(save_path, "/centile_plots/", filename, "_f_comp.rds"))
print("SUCCESS")
