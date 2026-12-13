#!/bin/bash
#SBATCH --job-name=rclone_transfer
#SBATCH --output=rclone_transfer_%j.log
#SBATCH --error=rclone_transfer_%j.err
#SBATCH --time=72:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1

~/rclone-v1.75.1-linux-amd64/rclone copy /mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc/nov_23_test.pdf box:Downloads \
  --progress \
  --transfers 8 \
  --checkers 16 \
  --log-file=rclone_transfer_${SLURM_JOB_ID}.log \
  --log-level INFO
