#!/usr/bin/env bash
# Download all Fusobacterium genome assemblies (GenBank, GCA_) from NCBI
# for the geNomad run. Idempotent: re-running resumes the rehydrate step.
#
# Usage:
#   bash scripts/download_fuso_genomes.sh [OUT_DIR]
# Env overrides:
#   TAXON          taxon name or taxid        (default: Fusobacterium)
#   NCBI_API_KEY   optional, raises rate limit
#   MAX_WORKERS    parallel downloads         (default: 5)
#
# Needs: datasets, dataformat (conda-forge ncbi-datasets-cli), unzip, seqkit.
# Run on a node with internet access (login node if compute nodes are offline).

set -euo pipefail

OUT="${1:-/data1/Kai/fuso_genomes}"
TAXON="${TAXON:-Fusobacterium}"
MAX_WORKERS="${MAX_WORKERS:-5}"
TMP_ROOT="/data1/Kai/tmp"          # never /tmp (shared)

mkdir -p "$OUT" "$TMP_ROOT"
export TMPDIR="$TMP_ROOT"
cd "$OUT"

for tool in datasets dataformat unzip seqkit; do
    command -v "$tool" >/dev/null 2>&1 || {
        echo "ERROR: '$tool' not found in PATH" >&2
        exit 1
    }
done

echo "[$(date +%F_%T)] taxon=$TAXON out=$OUT"

# 1. Metadata first: how many assemblies, what quality.
if [ ! -s metadata.jsonl ]; then
    datasets summary genome taxon "$TAXON" \
        --assembly-source GenBank \
        --exclude-atypical \
        --as-json-lines > metadata.jsonl
fi
n_meta=$(wc -l < metadata.jsonl)
echo "[$(date +%F_%T)] assemblies listed by NCBI: $n_meta"
dataformat tsv genome --inputfile metadata.jsonl > metadata.tsv

# 2. Dehydrated package (small zip), then rehydrate (resumable).
if [ ! -d pkg/ncbi_dataset ]; then
    datasets download genome taxon "$TAXON" \
        --assembly-source GenBank \
        --exclude-atypical \
        --include genome \
        --dehydrated \
        --filename fuso_dehydrated.zip
    mkdir -p pkg
    unzip -o -q fuso_dehydrated.zip -d pkg
fi
datasets rehydrate --directory pkg --max-workers "$MAX_WORKERS"

# 3. One FASTA per assembly: fna/<accession>.fna
mkdir -p fna
find pkg/ncbi_dataset/data -mindepth 2 -maxdepth 2 -name '*_genomic.fna' | sort |
while read -r f; do
    acc=$(basename "$(dirname "$f")")
    [ -s "fna/${acc}.fna" ] || cp "$f" "fna/${acc}.fna"
done
n_fna=$(find fna -name '*.fna' | wc -l)
echo "[$(date +%F_%T)] fna files: $n_fna (listed: $n_meta)"
[ "$n_fna" -eq "$n_meta" ] || echo "WARNING: fna count != metadata count, check before running geNomad" >&2

# 4. Basic stats for QC and for choosing --splits / resources later.
seqkit stats -a -T fna/*.fna > fna_stats.tsv
echo "[$(date +%F_%T)] done. See metadata.tsv and fna_stats.tsv"
