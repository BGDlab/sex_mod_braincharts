# Re-score the case-control test samples with the out-of-sample pipeline
# (scoring_new_data/oos_reference_scores.R), for comparison with the main analyses'
# scores in compare_centile_pipelines.Rmd.
#
# Every study_site is relabelled with a fake name, so the pipeline treats each one as a new
# site and re-estimates its site effects from that site's controls (dx == "CN").
#
# For each sample, reads   <base_path>/<sample>_test_centiles.csv
#              and writes  <base_path>/<sample>_test_centiles_OOS.csv
# The output keeps the input columns, with study_site restored to the real labels, plus
# <pheno>_centile and <pheno>_z from the OOS pipeline.
#
# Run from anywhere, e.g. Rscript code/sharing_code/oos_score_patient_samples.R

library(data.table)

base_path <- "/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc"
scorer    <- file.path(base_path, "scoring_new_data/oos_reference_scores.R")
model_dir <- file.path(base_path, "models_to_share")
work_dir  <- file.path(base_path, "oos_patient_tmp")   #relabelled inputs and logs

#sample -> --total setting (match the *_mean_scores.csv each is compared against)
samples <- list(
  cv_sample_A_MDD  = "FALSE",
  cv_sample_B_ADHD = "FALSE",
  cv_sample_B_SCZ  = "TRUE"
)
min_ref <- 100   #the pipeline's default

dir.create(work_dir, showWarnings = FALSE)
all_phenos <- readLines(file.path(base_path, "scoring_new_data/all_phenos.txt"))

#install/check the pinned packages once, then skip it in each run below
stopifnot(system2("Rscript", c(scorer, "--install_only")) == 0)

for (s in names(samples)) {
  total <- samples[[s]]
  message("\n==== ", s, " (total = ", total, ") ====")
  df <- fread(file.path(base_path, paste0(s, "_test_centiles.csv")),
              na.strings = c("NA", "", '""'))

  #drop the main analyses' scores so they can't be mistaken for the OOS ones
  df[, grep("_(z|centile)$", names(df), value = TRUE) := NULL]

  #fake site labels, so every site is scored as new
  sites <- sort(unique(as.character(df$study_site)))
  fake  <- setNames(sprintf("OOS_site_%03d", seq_along(sites)), sites)
  stopifnot(!any(fake %in% sites))
  df[, real_study_site := as.character(study_site)]
  df[, study_site := fake[real_study_site]]

  #controls per site: sites under min_ref will come back NA
  n_cn <- df[dx == "CN", .N, by = real_study_site]
  small <- setdiff(sites, n_cn[N >= min_ref, real_study_site])
  if (length(small) > 0)
    message(length(small), " site(s) with < ", min_ref, " controls will be NA: ",
            paste(small, collapse = ", "))

  in_csv  <- file.path(work_dir, paste0(s, "_oos_input.csv"))
  phenos  <- file.path(work_dir, paste0(s, "_phenos.txt"))
  out_csv <- file.path(work_dir, paste0(s, "_oos_output.csv"))
  fwrite(df, in_csv)
  writeLines(intersect(all_phenos, names(df)), phenos)

  status <- system2("Rscript", c(scorer, "--skip_install",
                                 "--df", in_csv,
                                 "--out_file", out_csv,
                                 "--pheno_list", phenos,
                                 "--model_dir", model_dir,
                                 "--total", total,
                                 "--ref_data", shQuote("dx == 'CN'"),
                                 "--min_ref", min_ref),
                    stdout = file.path(work_dir, paste0(s, "_log.txt")),
                    stderr = file.path(work_dir, paste0(s, "_log.txt")))
  if (status != 0) {
    warning(s, ": scoring failed, see ", file.path(work_dir, paste0(s, "_log.txt")))
    next
  }

  #restore the real site labels and save next to the main analyses' scores
  out <- fread(out_csv, na.strings = c("NA", "", '""'))
  stopifnot(nrow(out) == nrow(df), identical(out$study_site, df$study_site))
  out[, study_site := real_study_site][, real_study_site := NULL]
  fwrite(out, file.path(base_path, paste0(s, "_test_centiles_OOS.csv")))
  message("wrote ", file.path(base_path, paste0(s, "_test_centiles_OOS.csv")))
}
