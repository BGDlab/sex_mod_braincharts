#!/bin/bash
#
#compile the 5 supplemental PDFs (one array task each) with compile_supp_pdfs.R
#run after the replot jobs (subjobs_replot.sh) and the test models' sex-diff csvs are done
#usage: sbatch code/subjob_compile_supp_pdfs.sh
#
#SBATCH --job-name=supp_pdfs
#SBATCH --array=1-5
#SBATCH --time=4:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=15G
#SBATCH --output=/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/code/jobfiles/combined_pdf/R-%A_%a.out
#SBATCH --error=/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/code/jobfiles/combined_pdf/R-%A_%a.err

BASE=/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc
source $BASE/code/check_branch.sh

PDFS=(fans_log_FALSE fans_log_TRUE fans_linear_FALSE fans_linear_TRUE sexdiff)
WHICH=${PDFS[$((SLURM_ARRAY_TASK_ID - 1))]}

echo "SLURM_ARRAY_TASK_ID: $SLURM_ARRAY_TASK_ID"
echo "PDF: $WHICH"

SINGULARITY_IMAGE="$BASE/containers/r_gamlss_0.3.0.sif"

script=$BASE/code/compile_supp_pdfs.R

echo "SCRIPT: $script"

#--env passes SUPP_PDF_N (if set) through --cleanenv for test runs on a few phenos
singularity run --cleanenv \
    --env SUPP_PDF_N=${SUPP_PDF_N:-} \
    -B $BASE \
    $SINGULARITY_IMAGE \
    Rscript $script $WHICH

# Done!
echo "Job finished running!"
