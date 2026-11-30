#!/usr/bin/env bash
# taxMyPhage on the complete genomes (partial sequences excluded).
# Database: taxmyphage install -db db/taxmyphage_db --db_version current  (downloaded 2026-11-27)
set -u
cd "$(dirname "$0")/.."
mkdir -p out/taxmyphage logs
for acc in $(cat input/complete_acc.txt); do
  f=input/split/phages.part_${acc}.fa
  [ -s "$f" ] || { echo "MISSING $f"; continue; }
  [ -s out/taxmyphage/$acc/Summary_taxonomy.tsv ] && { echo "skip $acc"; continue; }
  taxmyphage run -i "$f" -t 8 -db db/taxmyphage_db \
    -o out/taxmyphage/$acc -p $acc -f > logs/taxmyphage_$acc.log 2>&1 \
    || echo "FAILED $acc"
done
