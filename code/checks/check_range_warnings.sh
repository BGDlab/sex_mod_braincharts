#!/bin/bash
# Count check_range() warnings in centile_calc.R job logs (subjobs_centile_calc.sh).
#
# centile_calc.R calls check_range() before scoring, so its .err log says when patients/controls fall outside the
# fit data's covariate range. The pb()/pvc() rebuild warnings in the same log give how many rows ("N value(s) of
# <var> outside the fitted range"); the largest N per job is reported as n_outside.
#
# Usage (from the repo root):
#   bash code/checks/check_range_warnings.sh                        # every centile_calc log in code/jobfiles/cv_test
#   bash code/checks/check_range_warnings.sh 1234567 1234568        # only these SLURM array job IDs (%A in R-%A_%a)
#   LOG_DIR=/path/to/logs bash code/checks/check_range_warnings.sh  # another log directory
#
# Output: one tab-separated row per job with a warning (job, split, total, pheno, dx, columns, n_outside), then a
# summary. Jobs whose .err has an R error, or whose .out lacks "Job finished running!", are listed separately.
# Set ALL=1 to also print jobs without warnings.

LOG_DIR=${LOG_DIR:-./code/jobfiles/cv_test}
if [ ! -d "$LOG_DIR" ]; then
  >&2 echo "log directory not found: $LOG_DIR (run from the repo root or set LOG_DIR)"
  exit 1
fi

#collect .out files: all, or only the given job IDs
out_files=()
if [ $# -eq 0 ]; then
  while IFS= read -r f; do out_files+=("$f"); done < <(find "$LOG_DIR" -maxdepth 1 -type f -name "R-*.out" | sort)
else
  for id in "$@"; do
    while IFS= read -r f; do out_files+=("$f"); done < <(find "$LOG_DIR" -maxdepth 1 -type f -name "R-${id}_*.out" | sort)
  done
fi

#keep centile_calc jobs only (the only job type in this dir that echoes PT_DF:)
calc_files=()
for f in "${out_files[@]}"; do
  grep -q "^PT_DF:" "$f" && calc_files+=("$f")
done

if [ ${#calc_files[@]} -eq 0 ]; then
  echo "No centile_calc logs found in $LOG_DIR${1:+ for job ID(s): $*}"
  exit 0
fi

for out in "${calc_files[@]}"; do
  err="${out%.out}.err"
  job=$(basename "$out" .out); job=${job#R-}
  model=$(awk -F': ' '/^TRAINING MODEL:/ {print $2; exit}' "$out")
  dx=$(awk -F': ' '/^DX:/ {print $2; exit}' "$out")
  pheno=$(basename "$model"); pheno=${pheno%%_*}
  split=$(echo "$model" | sed -nE 's#.*cv_sample_([AB])_test.*#\1#p')
  total=$(echo "$model" | sed -nE 's#.*total(TRUE|FALSE).*#\1#p')
  #mode tag for sensitivity runs (weighted_/age2plus_ model dirs)
  case "$model" in */weighted_*) total="${total}_weighted" ;; */age2plus_*) total="${total}_age2plus" ;; esac

  status="ok"
  grep -q "Job finished running!" "$out" || status="unfinished"
  if [ -f "$err" ] && grep -qE "^Error|Execution halted|Killed" "$err"; then status="failed"; fi

  cols=""; n_out=0
  if [ -f "$err" ]; then
    #columns check_range() flagged (numeric range, categorical levels, missing columns)
    cols=$(sed -nE 's/.*Mismatch in (numeric range|categorical values) for column: ([^ ]+).*/\2/p; s/.*Column ([^ ]+) not found in new dataframe.*/\1(missing)/p' "$err" \
           | sort -u | paste -sd, -)
    #largest per-term count of rows outside a smooth's fitted range
    n_out=$(sed -nE 's/.*: ([0-9]+) value\(s\) of .* outside the fitted range.*/\1/p' "$err" | sort -n | tail -1)
    n_out=${n_out:-0}
  fi
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$job" "${split:-?}" "${total:-?}" "${pheno:-?}" "${dx:-?}" "${cols:--}" "$n_out" "$status"
done | awk -F'\t' -v all="${ALL:-0}" '
BEGIN { OFS = "\t" }
{
  n++
  if ($8 != "ok") bad[++nbad] = $1 " (" $8 "): " $4 " " $5 " split " $2 " total " $3
  if ($6 != "-") {
    nwarn++
    rows += $7
    ncol = split($6, cs, ",")
    for (i = 1; i <= ncol; i++) bycol[cs[i]]++
    bydx[$5]++; bysplit[$2]++; bytotal[$3]++
  }
  if ($6 != "-" || all == 1) {
    if (!header++) print "job", "split", "total", "pheno", "dx", "columns", "n_outside"
    print $1, $2, $3, $4, $5, $6, $7
  }
}
END {
  printf "\n== %d centile_calc job(s) scanned; check_range() warned in %d (%.1f%%)\n", n, nwarn, n ? 100 * nwarn / n : 0
  if (nwarn) {
    printf "   rows outside a fitted range, summed over warned jobs: %d (max per job, from pb()/pvc() warnings)\n", rows
    printf "   by column:"; for (k in bycol) printf " %s=%d", k, bycol[k]; printf "\n"
    printf "   by dx:";     for (k in bydx) printf " %s=%d", k, bydx[k];   printf "\n"
    printf "   by split:";  for (k in bysplit) printf " %s=%d", k, bysplit[k]; printf "\n"
    printf "   by total:";  for (k in bytotal) printf " %s=%d", k, bytotal[k]; printf "\n"
  }
  if (nbad) {
    printf "\n== %d job(s) failed or unfinished (warning counts may be incomplete):\n", nbad
    for (i = 1; i <= nbad; i++) print "   " bad[i]
  }
}'
