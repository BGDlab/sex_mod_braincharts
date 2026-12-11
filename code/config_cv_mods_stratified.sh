#!/bin/bash
#script to write config file for sex-stratified models (fit_cv_mods_stratified.R), run w/ subjobs_cv_mods_stratified.sh
#for each test split, the job:
#  1. refits the other split's training BestMod in each sex on the TRAINING split's csv (lambdas re-selected)
#  2. refits those per-sex models on the TEST split's csv with lambdas fixed
#  3. compares them to the sex-moderated test model (<pheno>_..._test_full_mod.rds), so fit_cv_mods_test.R has to have
#     run first - lines without a test full_mod are skipped
#one config file covering both splits and total=FALSE/TRUE
#run from outside code dir

#PATHS
data_path=./data
config_path=./code/config_files
pheno_lists=./pheno_lists
#hardcoding sim df for consistency across phenos and splits
sim_df=$(realpath $data_path/v3_full_sim.rds)

#only global phenos for now (pheno_lists/<cat>.txt)
pheno_cats="global_vols"
totals="FALSE TRUE"
log_age="TRUE" #pvc sex coding is only set up for log age

rerun="FALSE"

while [[ "$#" -gt 0 ]]; do
  case "$1" in
    --rerun) rerun="$2"; shift 2 ;;
    *) echo "Unknown parameter: $1"; exit 1 ;;
  esac
done

#make config file dir or remove old file if necessary
if [[ "$rerun" == "TRUE" ]]; then
  date_tag=$(date +%Y%m%d)
  config_file=$config_path/cv_stratified_logAge${log_age}_rerun${date_tag}_config.txt
else
  config_file=$config_path/cv_stratified_logAge${log_age}_config.txt
fi
mkdir -p $config_path
rm -f $config_file
touch $config_file

#log dir
mkdir -p ./code/jobfiles/cv_strat

for total in $totals
do
  #LOOP THROUGH TEST SPLITS; the training model & training csv come from the other split
  for split in A B
  do
    if [[ "$split" == "A" ]]; then train_split=B; else train_split=A; fi
    echo "prepping: total = $total, test split = $split, train split = $train_split"

    for pheno_cat in $pheno_cats
    do
      pheno_list=$(realpath $pheno_lists/${pheno_cat}.txt)

      #test models (fit_cv_mods_test.R output) - stratified outputs go in the same dir
      save_path=./cv_sample_${split}_test/${pheno_cat}_total${total}_logAge${log_age}_pbmods
      if ! [ -d $save_path/model_objs ]; then
        echo "Warning: no test dir $save_path (run fit_cv_mods_test.R first), skipping $pheno_cat" >&2
        continue
      fi
      save_path=$(realpath $save_path)

      #training models
      train_dir=$(realpath ./cv_sample_${train_split}_train)

      while read -r pheno_line
      do
        [[ -z "$pheno_line" ]] && continue

        #csvs - handle optional _logPheno*_ in filename
        mapfile -t test_matches < <(find $(realpath $data_path/cv_sample_${split}_dfs) -type f -name "${pheno_line}_total${total}*logAge${log_age}.csv" 2>/dev/null)
        mapfile -t train_matches < <(find $(realpath $data_path/cv_sample_${train_split}_dfs) -type f -name "${pheno_line}_total${total}*logAge${log_age}.csv" 2>/dev/null)
        if [ ${#test_matches[@]} -gt 1 ] || [ ${#train_matches[@]} -gt 1 ]; then
          echo "Error: Multiple CSV files found for $pheno_line (total$total):"
          printf '%s\n' "${test_matches[@]}" "${train_matches[@]}"
          exit 1
        elif [ ${#test_matches[@]} -eq 0 ] || [ ${#train_matches[@]} -eq 0 ]; then
          echo "Warning: No test ($split) or training ($train_split) CSV found for $pheno_line (total$total), skipping" >&2
          continue
        fi
        test_csv="${test_matches[0]}"
        train_csv="${train_matches[0]}"

        #training BestMod - handle optional _logPheno*_ in directory names; skip weighted & age2plus versions
        mapfile -t mod_matches < <(find "$train_dir" -path "*${pheno_cat}_total${total}*logAge${log_age}_pbmods/model_objs/*" \
          ! -path "*weighted*" ! -path "*age2plus*" -type f -name "${pheno_line}_*BestMod.rds" 2>/dev/null)
        if [ ${#mod_matches[@]} -ne 1 ]; then
          echo "Warning: ${#mod_matches[@]} training BestMods found in $train_dir for $pheno_line (total$total), skipping" >&2
          printf '%s\n' "${mod_matches[@]}" >&2
          continue
        fi
        og_mod="${mod_matches[0]}"

        #sex-moderated test model to compare against (same name fit_cv_mods_test.R gives it)
        filename=$(basename "$og_mod" .rds)
        filename="${filename%_BestMod}_test"
        if ! [ -f "$save_path/model_objs/${filename}_full_mod.rds" ]; then
          echo "Warning: no test full_mod for $pheno_line (total$total) in $save_path, skipping" >&2
          continue
        fi

        #skip finished phenos if rerunning (female comparison png is the last output; jobs that finished before the
        #pngs were added rerun, but load their saved models instead of refitting)
        if [[ "$rerun" == "TRUE" && -f "$save_path/centile_plots/${filename}_f_comp.png" ]]; then
          echo "Skipping $pheno_line (total$total, test $split): stratified outputs found"
          continue
        fi

        #test csv, training model, save path, total, sim df, training csv (tab-delimited)
        echo -e "$test_csv\t$og_mod\t$save_path\t$total\t$sim_df\t$train_csv" >> "$config_file"
      done < "$pheno_list"
    done
  done
done

#add numbering
nl "$config_file" > temp.txt && mv temp.txt "$config_file"
n_jobs=$(wc -l < $config_file | tr -d ' ')
echo "$n_jobs models to fit in $config_file"
if [[ "$n_jobs" -gt 0 ]]; then
  echo "submit with: sbatch --array=1-${n_jobs} code/subjobs_cv_mods_stratified.sh $(realpath $config_file)"
fi
