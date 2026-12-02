#!/usr/bin/env bash
# Cluster tier-A RBP proteins (sequence level) and draw the genome x cluster figures.
# Needs on PATH: seqkit, mmseqs (mmseqs2), python with pandas/matplotlib/scipy.
# Temp files go to $TMP_ROOT (default /data1/Kai/tmp), never /tmp.
set -euo pipefail
TMP_ROOT="${TMP_ROOT:-/data1/Kai/tmp}"
ID="${ID:-0.5}"      # exploratory thresholds, not literature-derived
COV="${COV:-0.8}"
mkdir -p "$TMP_ROOT/mm"

seqkit grep -n -r -p '\|tierA\|' results/rbp_candidates.faa > "$TMP_ROOT/tierA.faa"
echo "tier A proteins: $(grep -c '>' "$TMP_ROOT/tierA.faa")"

mmseqs easy-cluster "$TMP_ROOT/tierA.faa" "$TMP_ROOT/mm/rbpA" "$TMP_ROOT/mm/work" \
  --min-seq-id "$ID" -c "$COV" --threads 8 -v 1
echo "clusters: $(cut -f1 "$TMP_ROOT/mm/rbpA_cluster.tsv" | sort -u | wc -l)"

python scripts/plot_rbp_clusters.py \
  --cluster "$TMP_ROOT/mm/rbpA_cluster.tsv" \
  --cand results/candidates.csv --rbp results/rbp_candidates.tsv \
  --outdir results/figures

# keep the small, reusable outputs in the repo
cp results/figures/rbp_cluster_table.tsv results/rbp_cluster_table.tsv
cut -f1 "$TMP_ROOT/mm/rbpA_cluster.tsv" | sort -u > "$TMP_ROOT/rbpA_reps.txt"
seqkit grep -f "$TMP_ROOT/rbpA_reps.txt" "$TMP_ROOT/tierA.faa" > results/rbp_tierA_cluster_reps.faa
