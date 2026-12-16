# Sex-Moderated Brain Charts
[![DOI](https://zenodo.org/badge/854610120.svg)](https://doi.org/10.5281/zenodo.21045685)

This repository correspond with the following preprint:
Gardner M, Dorfschmidt L, Zimmerman D, et al. Brain charts for neuroanatomical sex differences across the human lifespan. bioRxiv. Published online January 1, 2026:2026.05.09.724029. doi:10.64898/2026.05.09.724029

> For instructions and information on calculating reference scores for new data from these models, see [scoring_new_data/README.md](scoring_new_data/README.md).

# Manuscript Analyses
## Data Prep and QC
Nearly all data prep, filtering, etc, is in `lbcc_eda.Rmd`. This includes identifying and writing lists of
imaging-derived phenotypes (IDPs) to test, which are saved in `pheno_lists/`
Data from the Children's Hospital of Philadelphia was first retrieved using `build_your_cohort_dev_mg.Rmd`

## Sex Effect Significance Testing
Each analysis step is run using 3 scripts: 
- a 'config' script that writes a config file
- an R script
- a 'subjob' script that submits the R script as a job to the compute cluster using argument specified in the config file(s)

Most config scripts take `--rerun TRUE` to write a config covering only phenotypes without finished output.

> **Note** The sex x age term is coded as `pvc(logAge_days`, with `sexEffect` = -1 female / +1 male. At the time
> writing this manuscript, gamlss 5.5-0 has a bug in pvc() with GAIC for a numeric `by` that `code/gamlss_fit_funs.R`
> fixes via `patch_pvc_gaic()` when sourced. Predictions also need [gamlssTools](https://github.com/BGDlab/gamlssTools/tree/dev) 
> with `pvc()` support (dev branch, commit c080639 or later). 

1. Prepare each split-half for model training: `code/config_cv_dfs.sh`, `code/prep_cv_dfs.R`, `code/subjobs_cv_dfs.sh`
```
#prep sex-moderated model dataframes
./code/config_cv_dfs.sh --log_age TRUE --total FALSE --logPheno FALSE
sbatch code/subjobs_cv_dfs.sh ./code/config_files/cv_sample_A_logPhenoFALSE_totalFALSE_logAgeTRUE_df_config.txt
sbatch code/subjobs_cv_dfs.sh ./code/config_files/cv_sample_B_logPhenoFALSE_totalFALSE_logAgeTRUE_df_config.txt

#prep dataframes with brain size covars for total-size-corrected models
./code/config_cv_dfs.sh --log_age TRUE --total TRUE --logPheno FALSE
sbatch code/subjobs_cv_dfs.sh ./code/config_files/cv_sample_A_logPhenoFALSE_totalTRUE_logAgeTRUE_df_config.txt
sbatch code/subjobs_cv_dfs.sh ./code/config_files/cv_sample_B_logPhenoFALSE_totalTRUE_logAgeTRUE_df_config.txt
```

2. Train sex-moderated models: `code/config_cv_mods.sh`, `code/fit_cv_mods.R`, `code/subjobs_cv_mods.sh`
```
./code/config_cv_mods.sh --total FALSE --log_age TRUE --sm "pb"
sbatch --array=1-478%200 /mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/code/subjobs_cv_mods.sh
```

3. Train sex-moderated models with correction for total brain size: `code/config_cv_mods.sh`, `code/fit_cv_total_mods.R`, `code/subjobs_cv_total_mods.sh`
```
./code/config_cv_mods.sh --total TRUE --log_age TRUE --sm "pb"
sbatch --array=1-478%200 /mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/code/subjobs_cv_total_mods.sh
```

4. Fit test models in alternate split-half: `code/config_cv_mods_test.sh`, `code/fit_cv_mods_test.R`, `code/subjobs_cv_mods_test.sh`
```
#sex-moderated models
#config
./code/config_cv_mods_test.sh --total FALSE --log_age TRUE
#submit
sbatch code/subjobs_cv_mods_test.sh ./code/config_files/cv_sample_A_totalFALSE_logAgeTRUE_test_config.txt
sbatch code/subjobs_cv_mods_test.sh ./code/config_files/cv_sample_B_totalFALSE_logAgeTRUE_test_config.txt
##############################################################
#sex-moderated, total-brain-size-corrected models
#config
./code/config_cv_mods_test.sh --total TRUE --log_age TRUE
#submit
sbatch code/subjobs_cv_mods_test.sh ./code/config_files/cv_sample_A_totalTRUE_logAgeTRUE_test_config.txt
sbatch code/subjobs_cv_mods_test.sh ./code/config_files/cv_sample_B_totalTRUE_logAgeTRUE_test_config.txt
```

5. Compile and visualize LR test results (main and sensitivity analyses): `review_test_models.Rmd`

### Sensitivity Analyses: Runner-Up Models
Tests each phenotype's second-best (second-lowest BIC) training model in the alternate split-half, as a check on the
BIC selection.
1. Select runner-up models and write a manifest: `code/select_runnerup_mods.R`
2. Fit test models: `code/config_cv_mods_test_runnerup.sh`, `code/fit_cv_mods_test.R`, `code/subjobs_cv_mods_test.sh`
```
./code/config_cv_mods_test_runnerup.sh --total FALSE --log_age TRUE
sbatch code/subjobs_cv_mods_test.sh ./code/config_files/cv_sample_A_totalFALSE_logAgeTRUE_test_runnerup_config.txt
sbatch code/subjobs_cv_mods_test.sh ./code/config_files/cv_sample_B_totalFALSE_logAgeTRUE_test_runnerup_config.txt
#repeat with --total TRUE
```
3. Compile results: `review_test_models.Rmd`

### Sensitivity Analyses: Weighting by SurfaceHoles
1. Prepare each split-half for model training: `code/sensitivity_df_prep.Rmd`
2. Train models weighted by QC: `code/config_cv_mods_weighted.sh`, `code/fit_cv_mods_weighted.R`, `code/subjobs_cv_mods_weighted.sh`
```
#sex-moderated models
#config
./code/config_cv_mods_weighted.sh --total FALSE --log_age TRUE
#submit
sbatch code/subjobs_cv_mods_weighted.sh ./code/config_files/cv_sample_A_totalFALSE_logAgeTRUE_weighted_config.txt
sbatch code/subjobs_cv_mods_weighted.sh ./code/config_files/cv_sample_B_totalFALSE_logAgeTRUE_weighted_config.txt
#repeat with --total TRUE
```

3. Fit test models in alternate split-half: `code/config_cv_mods_test_weighted.sh`, `code/fit_cv_mods_test_weighted.R`, `code/subjobs_cv_mods_test_weighted.sh`
```
#sex-moderated models
#config
./code/config_cv_mods_test_weighted.sh --total FALSE --log_age TRUE 
#submit
sbatch code/subjobs_cv_mods_test_weighted.sh ./code/config_files/cv_sample_A_totalFALSE_logAgeTRUE_weighted_test_config.txt
sbatch code/subjobs_cv_mods_test_weighted.sh ./code/config_files/cv_sample_B_totalFALSE_logAgeTRUE_weighted_test_config.txt
##############################################################
#repeat with --total TRUE
```

4. Compile and visualize results: LR tests in `review_test_models.Rmd`; case-control analyses (see below, with `--weighted TRUE`) in `review_centile_test.Rmd`

### Sensitivity Analyses: Restricting to Ages 2+
Refits the best cortical thickness models on participants age 2+ only, using the same training/test split structure.
1. Prepare each split-half: `code/sensitivity_df_prep.Rmd` ("Cortical Thickness without Infants")
2. Train age-2+ models in each split-half: `code/config_cv_mods_age2plus.sh`, `code/fit_cv_mods_age2plus.R`, `code/subjobs_cv_mods_age2plus.sh`
```
./code/config_cv_mods_age2plus.sh --total FALSE --log_age TRUE
sbatch --array=1-<n config lines> code/subjobs_cv_mods_age2plus.sh ./code/config_files/cv_sample_A_totalFALSE_logAgeTRUE_age2plus_config.txt
sbatch --array=1-<n config lines> code/subjobs_cv_mods_age2plus.sh ./code/config_files/cv_sample_B_totalFALSE_logAgeTRUE_age2plus_config.txt
#repeat with --total TRUE
```
3. Fit test models in alternate split-half: `code/config_cv_mods_test_age2plus.sh`, `code/fit_cv_mods_test_age2plus.R`, `code/subjobs_cv_mods_test_age2plus.sh`
```
./code/config_cv_mods_test_age2plus.sh --total FALSE --log_age TRUE
sbatch code/subjobs_cv_mods_test_age2plus.sh ./code/config_files/cv_sample_A_totalFALSE_logAgeTRUE_age2plus_test_config.txt
sbatch code/subjobs_cv_mods_test_age2plus.sh ./code/config_files/cv_sample_B_totalFALSE_logAgeTRUE_age2plus_test_config.txt
#repeat with --total TRUE
```
4. Compile and visualize results: LR tests in `review_test_models.Rmd`; case-control analyses (with `--age2plus TRUE`) in `review_centile_test.Rmd`

### Sex-Stratified Models
Refits each global phenotype's training model separately in each sex (penalties re-selected in the training split,
then fixed in the test split) and compares the result to the sex-moderated test model. Needs the step 4 test models.
`code/config_cv_mods_stratified.sh`, `code/fit_cv_mods_stratified.R`, `code/subjobs_cv_mods_stratified.sh`
```
./code/config_cv_mods_stratified.sh
sbatch --array=1-<n jobs> code/subjobs_cv_mods_stratified.sh ./code/config_files/cv_stratified_logAgeTRUE_config.txt
```
Plotted in `global_pheno_plots.Rmd` ("Sex-stratified comparisons").

## Sex-Difference Trajectories
Sex differences in median and variability are computed on a common age grid (`data/v3_full_sim.rds`) by
`process_sex_diffs()` (`code/sex_diff_funs.R`) when the test models are fit (step 4 above).
- `review_trajectories.Rmd`: integrals (sex dominance), lifespan proportions, peaks, trajectory grouping and clustering
- `global_pheno_plots.Rmd`: global phenotype trajectories with bootstrap CIs and milestones, training BIC distributions, sex-stratified comparisons
- `spin_tests.Rmd`: spatial permutation tests between sex-bias maps, and between sex-bias and case-control maps (functions in `code/spin_funs.R`)
- `code/review_setup.R`: shared setup sourced by the review notebooks (packages, phenotype lists, `rs_integral()`, `filter_sensitivity()`)

Derivatives in the saved `*_uniform_sexdiffs.csv` files are taken with respect to log age; `deriv_log_to_linear()`
(`code/boot_funs.R`) converts them to linear age when the curves are read.

### Bootstrap Confidence Intervals
Resamples each test split (stratified by site x sex) and refits its test model.
1. Write the config: `code/config_boot_mods.sh`
```
./code/config_boot_mods.sh --total TRUE --log_age TRUE
```
2. Submit one array job per config line, one task per bootstrap: `code/submit_boot_mods.sh` 
(calls `code/subjobs_boot_mods.sh` and `code/fit_boot_mods.R`; helpers in `code/boot_funs.R`)
```
./code/submit_boot_mods.sh --config ./code/config_files/boot_global_vols_totalTRUE_logAgeTRUE_config.txt --n_boot 1000
```
3. Simultaneous bands and milestone CIs: `code/subjob_boot_traj_cis.sh`, `code/boot_traj_cis.R`
```
sbatch ./code/subjob_boot_traj_cis.sh ./cv_sample_A_boot/global_vols_totalTRUE_logAgeTRUE_boot \
  ./cv_sample_B_boot/global_vols_totalTRUE_logAgeTRUE_boot ./data/glob_traj_boot_cis.rds
```
4. Plot: `global_pheno_plots.Rmd`

## Case-Control Analyses of Normative Scores
> For sensitivity analyses, run config with --weighted TRUE or --age2plus TRUE 

1. Derive normative scores from each split-half's sex-moderated model: `code/config_centile_calc.sh`, `code/centile_calc.R`, `code/subjobs_centile_calc.sh`
```
#config
./code/config_centile_calc.sh --total FALSE --log_age TRUE
#submit
sbatch --array=1-<n config lines> code/subjobs_centile_calc.sh ./code/config_files/cv_sample_A_totalFALSE_logAgeTRUE_centtest_config.txt
sbatch --array=1-<n config lines> code/subjobs_centile_calc.sh ./code/config_files/cv_sample_B_totalFALSE_logAgeTRUE_centtest_config.txt
#repeat with --total TRUE
```
2. Average cases' scores across split-halves and run analyses: `code/config_centile_test.sh`, `code/centile_test.R`, `code/subjobs_centile_test.sh`
```
#config
./code/config_centile_test.sh --total FALSE --log_age TRUE
#submit (one task per diagnosis)
sbatch --array=1-6 code/subjobs_centile_test.sh ./code/config_files/cv_mods_totalFALSE_logAgeTRUE_centext_config.txt
#repeat with --total TRUE
```
3. Compile and visualize results: `review_centile_test.Rmd`; spatial comparisons with sex bias in `spin_tests.Rmd`

## Figures
Main manuscript figures were assembled using `format_figures.Rmd`, with journal specs and shared layouts in `code/fig_specs.R`.
### Supplemental PDFs
1. Replot centile fans: `code/config_replot.sh`, `code/replot_centiles.R`, `code/subjobs_replot.sh`. Each job writes the
same log-age model on a log-scaled and a linear age axis (`<pheno>_<TRAIN|TEST>_<log|linear>_plot.png` in each model dir's `replot/`).
Uncorrected models show data points with site and FreeSurfer version residualized; total-corrected models show no points.
Fans are drawn on the shared sim grid (`data/v3_full_sim.rds`, trimmed to each split's age range), so the total-size covariate
is held at its full-sample mean.
```
for total in FALSE TRUE; do for tt in TRAIN TEST; do
  ./code/config_replot.sh --total $total --log_age TRUE --train_test $tt
  for split in A B; do
    cfg=./code/config_files/cv_sample_${split}_total${total}_logAgeTRUE_${tt}_replot_config.txt
    sbatch --array=1-$(wc -l < $cfg) code/subjobs_replot.sh $cfg
  done
done; done
```
2. Compile PDFs (array of 5 tasks): `code/compile_supp_pdfs.R`, `code/subjob_compile_supp_pdfs.sh`. Fan pages show one phenotype
each: train A | test B on top, train B | test A below. Set `SUPP_PDF_N=3` to check the layout on the first few phenotypes.
```
sbatch code/subjob_compile_supp_pdfs.sh
```
Outputs in `figs/supp_pdfs/`: `centile_fans_logAge.pdf`, `centile_fans_logAge_totalCorrected.pdf`, `centile_fans_linearAge.pdf`,
`centile_fans_linearAge_totalCorrected.pdf`, and `sex_diff_trajectories.pdf` (sex differences in median and variability,
total-corrected test models, one line per split).

Other scripts used for plotting, formatting, and viewing figures are `code/grab_pngs.R`, `code/plot_cv_brain.R`, and `code/subjob_grab_pngs.sh`. Figures for presentations are in `presentation_figs.Rmd`.

## Misc
- `code/gamlss_fit_funs.R`: helper functions used to fit gamlss models
- `code/sex_diff_funs.R`: sex-difference trajectories from fitted models (`process_sex_diffs()`)
- `code/boot_funs.R`: bootstrap resampling, trajectory milestones (`traj_points()`), log-to-linear-age derivatives
- `code/check_branch.sh`: sourced by subjob scripts; stops a job if the cluster checkout is on the wrong branch
- `code/centile_cor.R`: check correlations between reference/normative scores derived from each split-half test model
- `code/combine_abcd_ukb_controls.R`: combine ABCD and UKB controls' full-model centiles (from `centile_calc.R`) into one wide csv
- `box_transfer.sh`: SLURM job that copies files to Box with rclone

### QC and Convergence Checks (`code/checks/`)
- `code/checks/check_errors.sh`: check errors from SLURM jobs
- `code/checks/config_check_convergence.sh`, `code/checks/check_convergence.R`, `code/checks/subjobs_check_convergence.sh`: stand-alone checks that models converged successfully
- `code/checks/check_test_lambdas.R`: check that every test model (main, weighted, age2plus, runner-up) kept its training model's penalties
- `code/checks/check_patch_pvc_gaic.R`: check that `patch_pvc_gaic()` is needed on the installed gamlss and that it selects the right penalty
- `code/checks/audit_aliased_levels.R`: flag shared models with aliased (NA) coefficients from empty factor levels
- `code/checks/test_fig_layouts.R`: render every `format_figures.Rmd` layout from dummy data, for tuning layouts locally
- `code/checks/test_rs_integral.R`: unit test for function calculating Riemann-Stieltjes integral `rs_integral()`

# Preparing Models for Sharing
Models are stripped of participant-level data with `gamlssTools::sanitize_gamlss()` before sharing. Code used to prepare
the models and test out-of-sample scoring pipelines are saved in `code/sharing_code/`.

# Out-of-Sample Scoring
The brain chart models fit in this paper can be used to calculate reference scores for new data.
See [scoring_new_data/README.md](scoring_new_data/README.md) for instructions.

# License
This work is licensed under CC BY-NC-ND 4.0. To view a copy of this license, visit https://creativecommons.org/licenses/by-nc-nd/4.0/
