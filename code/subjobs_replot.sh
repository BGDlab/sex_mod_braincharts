#!/bin/bash
#
#SBATCH --job-name=replots
#SBATCH --time=2:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --array=1-244%100
#SBATCH --mem-per-cpu=7G
#SBATCH --output=/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/code/jobfiles/cv_plot/R-%A_%a.out
#SBATCH --error=/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/code/jobfiles/cv_plot/R-%A_%a.err

BASE=/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc
source $BASE/code/check_branch.sh

CONFIGFN=$1

echo "Config file: $CONFIGFN"
echo "SLURM_ARRAY_TASK_ID: $SLURM_ARRAY_TASK_ID"

#PARSE CONFIG FILE (col 1 = task id added by `nl`)
DF=$(awk        -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $2}' $CONFIGFN )
MODEL=$(awk     -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $3}' $CONFIGFN )
TRAINTEST=$(awk -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $4}' $CONFIGFN )
TOTAL=$(awk     -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $5}' $CONFIGFN )
SPLIT=$(awk     -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $6}' $CONFIGFN )
SAVE_PATH=$(awk -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $7}' $CONFIGFN )
SIMDF=$(awk     -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $8}' $CONFIGFN )

echo "DF: $DF"
echo "MODEL: $MODEL"
echo "TRAIN/TEST: $TRAINTEST"
echo "TOTAL: $TOTAL"
echo "SPLIT: $SPLIT"
echo "SAVE PATH: $SAVE_PATH"
echo "SIM DF: $SIMDF"

#------------------

SINGULARITY_IMAGE="$BASE/containers/r_gamlss_0.3.0.sif"

script=$BASE/code/replot_centiles.R

echo "SCRIPT: $script"

singularity run --cleanenv \
    -B $BASE \
    $SINGULARITY_IMAGE \
    Rscript $script $DF $MODEL $TRAINTEST $TOTAL $SPLIT $SAVE_PATH $SIMDF


# Done!
echo "Job finished running!"
