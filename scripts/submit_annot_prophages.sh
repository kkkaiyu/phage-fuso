#!/bin/bash
# Submit run_annot_prophages.pbs as NLANES parallel lanes (lane i takes every NLANES-th prophage).
# Usage: scripts/submit_annot_prophages.sh [NLANES=4] [FA_DIR] [OUT]
#   DRYRUN=1 prints the qsub commands only.
# Resumable: finished prophages are skipped, so a failed lane can be re-submitted with the same
# NLANES. Never change NLANES for the same OUT while lanes are running or unfinished.
cd "$(dirname "$0")/.." || exit 1
NLANES="${1:-4}"
FA_DIR="${2:-results/prophages_wide}"
OUT="${3:-out/prophage_annot_wide}"
mkdir -p out/logs
n=$(ls "$FA_DIR"/*_pp[0-9]*.fna 2>/dev/null | wc -l)
[ "$n" -gt 0 ] || { echo "ERROR: no *_pp<N>.fna in $FA_DIR"; exit 1; }
echo "$n prophages, $NLANES lanes -> $OUT"
for ((i = 0; i < NLANES; i++)); do
  cmd=(qsub -N "annot_lane$i" -o "out/logs/annot_lane$i.log" \
       -v "LANE=$i,NLANES=$NLANES,FA_DIR=$FA_DIR,OUT=$OUT" scripts/run_annot_prophages.pbs)
  if [ -n "$DRYRUN" ]; then echo "${cmd[@]}"; else "${cmd[@]}"; fi
done
