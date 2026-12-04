#!/usr/bin/env bash
# Submit NLANES geNomad lane jobs (see run_genomad_lane.pbs).
# Usage: bash scripts/submit_genomad.sh [NLANES] [BATCH_DIR] [OUT_DIR]
#   NLANES defaults to 4 (4 lanes x ppn 10 = 40 cores).
# Set DRYRUN=1 to print the qsub commands without submitting.
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
NLANES="${1:-4}"
BATCH_DIR="${2:-$REPO/out/genomad_batches}"
OUT_DIR="${3:-$REPO/out/genomad}"

n=$(ls "$BATCH_DIR"/batch_*.fna 2>/dev/null | wc -l)
[ "$n" -gt 0 ] || { echo "ERROR: no batch_*.fna in $BATCH_DIR" >&2; exit 1; }
[ "$NLANES" -le "$n" ] || { echo "note: only $n batches, using $n lane(s)"; NLANES="$n"; }
mkdir -p "$REPO/logs"

echo "batches=$n lanes=$NLANES batch_dir=$BATCH_DIR out_dir=$OUT_DIR"
for ((l = 0; l < NLANES; l++)); do
    cmd=(qsub -N "genomad_lane$l"
         -v "LANE=$l,NLANES=$NLANES,BATCH_DIR=$BATCH_DIR,OUT_DIR=$OUT_DIR"
         "$REPO/scripts/run_genomad_lane.pbs")
    if [ "${DRYRUN:-0}" = 1 ]; then echo "${cmd[*]}"; else "${cmd[@]}"; fi
done
