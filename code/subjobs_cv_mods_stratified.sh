#!/bin/bash
#
#SBATCH --job-name=cv_strat
#SBATCH --time=120:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=18G
#SBATCH --output=/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/code/jobfiles/cv_strat/R-%A_%a.out
#SBATCH --error=/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/code/jobfiles/cv_strat/R-%A_%a.err

#array job over a config file from config_cv_mods_stratified.sh, e.g.
#sbatch --array=1-<n lines> code/subjobs_cv_mods_stratified.sh <config file>

CONFIGFN=$1

echo "Config file: $CONFIGFN"
echo "SLURM_ARRAY_TASK_ID: $SLURM_ARRAY_TASK_ID"

#PARSE CONFIG FILE
DF=$(awk -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $2}' $CONFIGFN )
MODEL=$(awk -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $3}' $CONFIGFN )
SAVE_PATH=$(awk -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $4}' $CONFIGFN )
TBV=$(awk -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $5}' $CONFIGFN )
SIMDF=$(awk -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $6}' $CONFIGFN )
TRAIN_DF=$(awk -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $7}' $CONFIGFN )

echo "TEST DF: $DF"
echo "TRAINING MODEL: $MODEL"
echo "TRAINING DF: $TRAIN_DF"
echo "SAVE_PATH: $SAVE_PATH"
echo "TBV-corrected: $TBV"
echo "SIM DF: $SIMDF"

if [[ -z "$TRAIN_DF" ]]; then
  echo "ERROR: no line $SLURM_ARRAY_TASK_ID (or no training csv column) in $CONFIGFN" >&2
  exit 1
fi

#------------------

BASE=/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/
source $BASE/code/check_branch.sh
SINGULARITY_IMAGE="/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/containers/r_gamlss_0.3.0.sif"

singularity run --cleanenv \
    -B $BASE \
    $SINGULARITY_IMAGE \
    Rscript $BASE/code/fit_cv_mods_stratified.R $DF $MODEL $SAVE_PATH $TBV $SIMDF $TRAIN_DF

# Done!
echo "Job finished running!"
