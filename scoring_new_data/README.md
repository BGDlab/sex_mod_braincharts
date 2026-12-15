# Calculating Out-of-Sample Reference Scores

This folder holds the code for scoring new (out-of-sample) brain MRI data against
the reference models from Gardner et al. For each subject and phenotype it
returns a standardized score (z-score) and centile benchmarked on the brain chart models.
Any batch (site) effects of your data are estimated and removed along the way.

## Quick start

1. **Get the code.** Download just this folder (under 1 MB) with a git sparse checkout:

   ```bash
   git clone --filter=blob:none --no-checkout --branch main https://github.com/BGDlab/sex_mod_braincharts.git
   cd sex_mod_braincharts
   git sparse-checkout set --no-cone '/scoring_new_data/'
   git checkout main
   ```

2. **Install R packages.** You need `dplyr`, `data.table`, `gamlss`, `gamlss2`, `devtools` and `remotes`.
   The scoring script installs pinned versions of `gamlssTools` and `gamlss2charts` from GitHub itself.
   See [Requirements](#requirements).

3. **Format your data** as one CSV with the columns in `data_dictionary.csv`. At
   minimum: `study_site`, `sexMale` (0/1), `logAge_days`, an `fs_version_*` column,
   and the phenotypes to score. If you have FreeSurfer output,
   `freesurfer_to_datadict.R` builds this CSV for you (see [Step 1](#step-1-optional-convert-freesurfer-output)).

4. **Score it.** Run the scoring script directly:

   ```bash
   Rscript scoring_new_data/oos_reference_scores.R \
     --df my_datadict.csv --total FALSE --out_file my_ref_scores.csv
   ```

   Or, on a SLURM cluster, score each phenotype as a separate job (see
   [Running on a SLURM cluster](#running-on-a-slurm-cluster)):

   ```bash
   bash scoring_new_data/submit_oos_reference_scores.sh \
     --df my_datadict.csv --total FALSE --out_file /path/to/my_ref_scores.csv
   ```

   Add `--ref_data "dx == 'CN'"` to estimate site effects from controls only, and
   use `--total TRUE` to score against brain-size-corrected models. See
   [Options](#options).

The output is your input CSV plus `<pheno>_z` and `<pheno>_centile` columns for
every phenotype scored.

---

The pipeline has two steps:

1. **(Optional) `freesurfer_to_datadict.R`** reshapes FreeSurfer output into the
   correct CSV format (described in `data_dictionary.csv`).
2. **`oos_reference_scores.R`** scores that CSV against the reference models.

If your data is already in the format described in `data_dictionary.csv`, skip
straight to [Step 2](#step-2-score-your-data).

---

## Step 1 (optional): convert FreeSurfer output

> **WARNING:** Step 1 of the pipeline is still under development and requires additional validation.
> Always visually inspect outputs to ensure correct compilation & renaming.

`freesurfer_to_datadict.R` reads FreeSurfer stats and writes a CSV with one row per scan
that's scorable by `oos_reference_scores.R`, including the correct column names and units.

It can be used to compile and rename the MRI phenotypes (i.e. just FreeSurfer outputs), 
or, when passed a CSV containing demographics, will return all columns (i.e. covariates)
necessary for generating reference scores.

Data will ultimately be formatted to match the columns described in `data_dictionary.csv`, 
including:

- 68 Desikan-Killiany regions × {surface area `SA`, gray matter volume `GM`,
  cortical thickness `CT`}, e.g. `lh.SA.bankssts`
- 32 subcortical volumes, e.g. `SUBC.Left.Hippocampus`
- global measures: `GMV`, `sGMV`, `WMV`, `CSF`, `CBV`, `TBV`, `mean.CT`,
  `total.SA`
- covariates: `fs_version_SA`/`_CT`/`_GM`, `study_site`, `sexMale`,
  `logAge_days`

It only needs base R, with no extra packages.

> **WARNING:** this script assumes data is cross-sectional (one demographics row per
> participant). The script also extracts SurfaceHole values for convenience but does 
> not do any QC filtering; you must remove poor-quality scans yourself.

### Input mode A: recon-all subject directories

Reads `<SUBJECTS_DIR>/<subj>/stats/{lh.aparc.stats, rh.aparc.stats, aseg.stats}`.

```bash
Rscript scoring_new_data/freesurfer_to_datadict.R \
  --subjects-dir /path/to/SUBJECTS_DIR \
  --demographics demo.csv --demo-id-col participant \
  --age-col age_years --age-units years --sex-col sex \
  --study MYSTUDY --site-col site \
  --fs-version FS7_T1 \
  --out my_datadict.csv
```

By default every folder under `--subjects-dir` that has a `stats/aseg.stats` is
converted. Pass `--subjects-list ids.txt` (one ID per line) to convert only some
subjects or to fix the row order. With a list, subjects that failed show up as
all-NA rows instead of being silently left out.

### Input mode B: `aparcstats2table` / `asegstats2table` group tables

```bash
Rscript scoring_new_data/freesurfer_to_datadict.R \
  --lh-area lh.area.tsv --rh-area rh.area.tsv \
  --lh-volume lh.vol.tsv --rh-volume rh.vol.tsv \
  --lh-thickness lh.thick.tsv --rh-thickness rh.thick.tsv \
  --aseg aseg.tsv \
  --demographics demo.csv --demo-id-col participant \
  --age-col age_years --age-units years --sex-col sex \
  --study MYSTUDY --site-col site \
  --fs-version FS6_T1 \
  --out my_datadict.csv
```

Make the tables with `aparcstats2table --hemi {lh,rh} --meas {area,volume,thickness}`
and `asegstats2table --meas volume`. Use either `--subjects-dir` or the tables,
not both.

### Demographics and labels

The demographics CSV is joined to the FreeSurfer subject IDs through
`--demo-id-col`, which defaults to `participant`. Without `--demographics`,
`sexMale`, `logAge_days` and `study_site` are left as NA and must be filled manually
prior to scoring.

| Option | What it does |
|---|---|
| `--age-col`, `--age-units` | Age at scan, in `days` (default), `weeks`, `months` or `years`. |
| `--age-type` | `birth` (default) adds 280 days of gestation to get post-conception age. Use `postconception` if the age column already is post-conception age. |
| `--ga-col`, `--ga-units` | Per-subject gestational age at birth, used instead of 280 days where it isn't NA. |
| `--sex-col` | Recoded to `sexMale` (1/0). `--male-values` / `--female-values` set which values count as male/female (defaults: `M,m,Male,male,MALE` and `F,f,Female,female,FEMALE`). Any other value becomes NA, with a warning, and those rows are not scored in Step 2. |
| `--study`, `--site-col` | `study_site` becomes `<study>_<site>`. Use a study label that won't clash with the training studies. |
| `--fs-version` | Fills `fs_version_SA`, `_CT` and `_GM`. Override them one at a time with `--fs-version-sa`/`-ct`/`-gm`. |

`--fs-version` should be one of the pipeline labels the models were trained on:
`FS7_T1`, `FS6_T1`, `FS7_T1T2`, `FS6_T1T2`, `FS5.3`, `FS6_T1FLAIR`,
`FS7_T1FLAIR`, `reconall-clinical`, `FSInfant`, `synthseg`, `synthseg-young`,
`synthseg-robust`, `Custom`. See `data_dictionary.csv` for details.

Details of how each FreeSurfer measure maps to a dictionary variable are in the
comment block at the top of `freesurfer_to_datadict.R`. Run it with `--help`
for the full list of options.

### Output

The CSV has a leading ID column (named by `--id-name`, default `participant`)
followed by the dictionary variables in dictionary order. Columns that are NA
for every subject are dropped. Columns that are missing for only some subjects
are reported once at the end of the run.

### Try it on the synthetic test data

`testdata_fs7/` contains fake outputs from FreeSurfer 7 for 3 synthetic subjects. 
See `testdata_fs7/README.md` for commands for both input modes. The
subject-directory version is:

```bash
Rscript scoring_new_data/freesurfer_to_datadict.R \
  --subjects-dir scoring_new_data/testdata_fs7 \
  --demographics scoring_new_data/testdata_fs7/demographics.csv \
  --demo-id-col participant --age-col age_years --age-units years --sex-col sex \
  --study TEST --site-col site \
  --fs-version FS7_T1 \
  --out scoring_new_data/testdata_fs7/test_output.csv
```

---

## Step 2: score your data

`oos_reference_scores.R` scores each phenotype in `--pheno_list` against the
reference models and adds z-score and centile columns to your data.

### Requirements

R with `dplyr`, `data.table`, `gamlss`, `gamlss2`, `devtools` and `remotes`. The script
also installs pinned versions of [`gamlssTools`](https://github.com/BGDlab/gamlssTools)
and [`gamlss2charts`](https://github.com/andy1764/gamlss2charts) (the commits are set at
the top of `oos_reference_scores.R`; `gamlss2charts` currently comes from a fork,
[`megardn/gamlss2charts`](https://github.com/megardn/gamlss2charts), until its
`predict_score()` changes are merged upstream).

`oos_reference_scores.R` uses the copy of `oos_reference_scores_helper_funs.R` in its
own folder, and only streams the helpers from GitHub if there is none. By default the
gamlss models are streamed from GitHub to save memory and space on your local machine.
To use the scripts offline, download the necessary gamlss models. Note that reference scores are calculated as 
an average across two models (each fit on a different split-half of the LBCC data, 
see Gardner et al for details); downloading only one set of models (i.e. only split A or B) 
may result in misleading reference scores. Pass the directory containing your local 
gamlss models to the script via `--model_dir`.

### Input data

`--df` must be a CSV whose columns follow `data_dictionary.csv`. Every row to be scored needs:

| Column | Notes |
|---|---|
| `study_site` | Batch variable (change it with `--batch`). New sites are fine: their effects are estimated from your reference rows and removed. Use labels that don't match the training sites (see [Output](#output)). |
| `sexMale` | Numeric, with Female = 0 and Male = 1. Any other value is an error. |
| `logAge_days` | log10 of post-conception age in days (age from birth in days + 280). |
| at least one of `fs_version_SA`, `fs_version_CT`, `fs_version_GM` | Must use the training labels listed in Step 1. |
| the phenotype columns | Any phenotypes you want scored. |
| `mean.CT`, `total.SA` | Only needed with `--total TRUE` (see below). `TBV` is scored as a phenotype with `--total FALSE`, and is needed as the volume covariate with `--total TRUE`. |

Rows missing `study_site`, `sexMale` or `logAge_days` are kept in the output but not
scored (their score columns are NA). The script warns at the start of the run with how many
rows that is and which columns are missing. Rows missing a phenotype are likewise not scored
for that phenotype.

### Run it

```bash
Rscript scoring_new_data/oos_reference_scores.R \
  --df my_datadict.csv \
  --total FALSE \
  --ref_data "dx == 'CN'" \
  --out_file my_ref_scores.csv
```

Run with `--help` (or with no arguments) to print the usage.

### Options

Options can be written as `--key value` or `--key=value`. Hyphens and
underscores are interchangeable (`--min-ref` = `--min_ref`).

| Option | Required | Default | Description |
|---|---|---|---|
| `--df` | yes | | CSV of data to score (a local path or URL). |
| `--total` | | `FALSE` | `TRUE` scores against models that correct for total brain size; `FALSE` against uncorrected models. See below. |
| `--out_file` | yes | | Where to write the output CSV. Its folder must already exist. |
| `--ref_data` | | none | Which rows define the reference group for estimating batch effects. Defaults to all rows; give either a condition on columns of `--df`, e.g. `"dx == 'CN'"`, or a path to a CSV of reference rows. Rows where the condition is NA (e.g. a missing `dx`) are left out of the reference group, with a warning, but still scored. |
| `--min_ref` | | `100` | Minimum number of reference rows a site needs for its batch effect to be reliably estimated. Sites with fewer get NA scores. Default based on authors' testing. |
| `--batch` | | `study_site` | Column holding the batch (site) variable whose effects will be estimated and removed. |
| `--pheno_list` | | all 244 phenotypes (`all_phenos.txt` on GitHub) | To score just a subset, pass a text file of phenotypes to score, one phenotype column name per line. Only phenotypes that are columns of `--df` are scored, so the default scores every phenotype your data has. |
| `--model_dir` | | none (stream from GitHub) | Alternatively, can point to a folder containing brain chart models. |
| `--model_ref` | | `main` | Branch, tag or commit SHA of `BGDlab/sex_mod_braincharts` to stream models from. Ignored when `--model_dir` is set. Pin a tag or SHA for reproducible results. |

#### `--total`: correcting for brain size

By default (`--total FALSE`), phenotypes are scored against uncorrected models.
With `--total TRUE`, each phenotype is modeled with a brain-size covariate:

- all volumes (regional, subcortical & global), `mean.CT`, and `total.SA` are corrected for `TBV`
- regional cortical thickness phenotypes correct for `mean.CT`
- regional surface area for `total.SA`

Those columns must then be present and non-missing. `TBV` has no
total-corrected model (it would be corrected for itself), so it is skipped
with `--total TRUE`. Run the script twice, once with `TRUE` and once with 
`FALSE`, to get both sets of scores.

#### `--ref_data`: estimating batch effects

When scoring out-of-sample data (i.e. subjects from study sites not seen in the
training data) offsets are estimated and removed before scoring. These estimates
can be done on the full group (i.e. all data in that batch, default), or, optionally, from 
a reference group (typically controls). Scores for all rows, patients included, are then 
relative to that reference group. Each site needs at least `--min_ref` reference
rows; otherwise scores are returned as NA. For more details, see [`gamlss2charts`](https://github.com/andy1764/gamlss2charts).

For rows where the `--ref_data` condition is NA, they are scored but not used to
estimate site effects (i.e. treated like non-reference data.

How it works: for each new site, the site effects of the training sites are removed from
every moment of the model that has one (`random(study_site)` in mu and sigma, and, for
some phenotypes, `study_site` as a fixed effect in nu). The model's parameters are then
predicted from its stored coefficients (`gamlssTools::predict_params()`), and
`gamlss2charts::predict_score()` estimates one shift per moment for the new site from its
reference rows. Because up to three shifts are estimated per site, small reference groups
give noisy scores, so keep `--min_ref` near its default.

### Output

`--out_file` contains every column of the input `--df`, in the same row order,
plus two columns for each phenotype that was scored:

- `<pheno>_z`: standardized score (average of the split A and B models)
- `<pheno>_centile`: the corresponding centile, between 0 and 1

The end of the run prints a SITES summary showing how each site was scored:

- **Out-of-sample** (the usual case): the site's offsets were re-estimated from its
  reference rows. Sites with fewer than `--min_ref` reference rows, or where
  re-estimation failed, are listed separately and get NA scores.
- **In-sample**: the site's label exactly matches a site in the models' training data (labels
  look like `study-ABIDE_site-NYU`). Those rows are scored by applying the offsets
  determined in model training. If you suspect this happened by coincidence (i.e.
  the data was NOT actually included in model training), give the site new label
  and re-run to estimate new batch effects.

### Running on a SLURM cluster

Scoring all 244 phenotypes in one R session can be slow. On a SLURM cluster,
`submit_oos_reference_scores.sh` splits the work into a job array with one
phenotype per task, then stitches the results back into a single file.

#### Files you need

The following scripts must all be in the same folder: `submit_oos_reference_scores.sh`,
`subjob_oos_reference_scores.sh`, `combine_oos_reference_scores.R`, `oos_reference_scores.R`,
and `oos_reference_scores_helper_funs.R`. `all_phenos.txt` is optional (streamed from GitHub
if missing).

The easiest way to get them is to download just this folder from the repository
(`main` branch) with a git sparse checkout:

```bash
git clone --filter=blob:none --no-checkout --branch main https://github.com/BGDlab/sex_mod_braincharts.git
cd sex_mod_braincharts
git sparse-checkout set --no-cone '/scoring_new_data/'
git checkout main
```

This gives you a `sex_mod_braincharts/` folder containing only `scoring_new_data/`
(under 1 MB). Run `git pull` inside `sex_mod_braincharts/` to get updates.
The models are streamed from GitHub as usual, unless you pass `--model_dir`.

#### Submitting

Run `submit_oos_reference_scores.sh` from a login node with `bash`. 
It takes the same options as `oos_reference_scores.R`, except `--pheno_list`:

```bash
bash scoring_new_data/submit_oos_reference_scores.sh \
  --df my_data.csv \
  --total FALSE \
  --ref_data "dx == 'CN'" \
  --out_file /path/to/my_ref_scores.csv
```

The submit script:

1. Copies `--df` to `<out_file stem>_array/df.csv`, adding a `.row_id` column
   that indexes the rows.
2. Scores every phenotype in `all_phenos.txt` that is a column of `--df`.
   Phenotypes that aren't in `--df` are skipped.
3. Checks and installs `gamlssTools` and `gamlss2charts` once, on the login
   node, so array tasks don't all install packages at the same time. The compute
   nodes need to see the same R library.
4. Submits the job array (`subjob_oos_reference_scores.sh`). Each task writes
   `<out_file stem>_array/scores/<pheno>.csv`, containing only the `.row_id`
   column and that phenotype's score columns, for the rows it scored. It also
   prints info about how each site was scored next to it in `<pheno>.sites.csv`
   (see [Output](#output)).
5. Submits a combine job (`combine_oos_reference_scores.R`) once the scoring
   array finishes to match each phenotype's scores back to the rows of `df.csv`
   they were derived from (saved as `--out_file`). Warns about any missing
   phenotypes, and prints the SITES summary (see [Output](#output)).

Logs for every task and for the combine step go to `<out_file stem>_array/logs/`.
The `<out_file stem>_array/` folder can be deleted once you've checked the
combined output.

Set these environment variables to configure the jobs:

| Variable | Default | Description |
|---|---|---|
| `SBATCH_ARGS` | none | Extra `sbatch` flags for the array tasks, e.g. `"--mem=16G --time=2:00:00 --partition=short"`. Each task defaults to 1 CPU, 8G memory and 1 hour. |
| `MAX_PARALLEL` | `50` | Maximum number of array tasks running at once. |

For example:

```bash
SBATCH_ARGS="--mem=16G --time=2:00:00" \
  bash scoring_new_data/submit_oos_reference_scores.sh \
  --df my_datadict.csv --total TRUE --out_file /path/to/my_ref_scores.csv
```

#### Cancelling and re-running

The combine job starts once every array task has ended, whether the tasks
succeeded or not, so a few failed phenotypes don't kill the whole set.
Because of this:

- **Cancelling the array still runs the combine job**, which stitches together
  whatever finished. To stop everything, cancel both jobs. The submit script
  prints both IDs:

  ```bash
  scancel <array job id> <combine job id>
  ```

- **Re-running failed tasks doesn't update the combined output.** Re-submit 
  just the failed ones with the same options as the original run, but with
  `--df` pointing to the copy in the work folder, so row numbers match:

  ```bash
  OOS_SCRIPT_DIR=scoring_new_data OOS_WORK_DIR=/path/to/my_ref_scores_array \
    sbatch --array=17,42 --output=/path/to/my_ref_scores_array/logs/score_%A_%a.out \
    scoring_new_data/subjob_oos_reference_scores.sh \
    --df /path/to/my_ref_scores_array/df.csv --total FALSE --ref_data "dx %in% 'CN'"
  ```

  Then run the combine step again once they finish:

  ```bash
  Rscript scoring_new_data/combine_oos_reference_scores.R \
    /path/to/my_ref_scores_array /path/to/my_ref_scores.csv
  ```
---
