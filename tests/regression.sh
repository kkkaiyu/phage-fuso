#!/usr/bin/env bash
# Regression test of the whole pipeline on the real data (it needs the server: genomes, geNomad, Phold).
#   bash tests/regression.sh           re-run every stage and compare with the recorded results
#   bash tests/regression.sh quick     same, without the slow stages (skani clustering, mmseqs)
#   bash tests/regression.sh record    write tests/expected/*.md5 from the CURRENT outputs (only after you checked them)
# Oracles: results that are tracked in git (results/known, results/scopes/nucleatum): `git diff` must stay empty
#          (the manifest holds a timestamp and is ignored); results that are not tracked: md5 lists in tests/expected/.
# A failing run leaves changed files in place, so `git diff` shows what moved; `git checkout -- <path>` undoes it.
set -u
cd "$(git rev-parse --show-toplevel)"
MODE=${1:-run}
EXP=tests/expected
FAIL=0
mkdir -p "$EXP"

REPRO="results/scopes/repro_wide/funnel.tsv results/scopes/repro_wide/prophages.tsv results/scopes/repro_wide/prophages.fna"
SPLIT=""
for f in prophages.tsv prophages.fna annotation_summary.tsv cds.tsv clusters.tsv cluster_summary.tsv skani_edges.tsv split_table.tsv; do
  SPLIT="$SPLIT results/scopes/repro_wide_split/$f"; done
GLOBAL="$(ls results/global/genomad/figures/*.png 2>/dev/null | tr '\n' ' ') results/global/genomad/genomad_qc_by_topology.tsv"

if [ "$MODE" = record ]; then
  md5sum $REPRO > $EXP/repro_wide.md5
  md5sum $SPLIT > $EXP/repro_wide_split.md5
  md5sum $GLOBAL > $EXP/global_plots.md5
  wc -l $EXP/*.md5; exit 0
fi

SLOW=1; [ "$MODE" = quick ] && SLOW=0

step() { local name=$1; shift; "$@" > /dev/null 2>&1 || { echo "ERROR  $name: $*"; FAIL=1; return 1; }; }
check_git() { local name=$1; shift
  if git diff --quiet -- "$@" ':!results/scopes/nucleatum/scope_manifest.json'; then echo "PASS   $name"
  else echo "FAIL   $name"; git diff --stat -- "$@" ':!results/scopes/nucleatum/scope_manifest.json' | tail -5; FAIL=1; fi; }
check_md5() { local name=$1 list=$2
  if md5sum --quiet -c "$list" 2>/dev/null; then echo "PASS   $name"
  else echo "FAIL   $name"; md5sum -c "$list" 2>&1 | grep -v ': OK$' | head -6; FAIL=1; fi; }

# 1. scope nucleatum (tracked): select -> summarize -> cluster -> overview
step "select nucleatum" fuso scope select --config config/scopes/nucleatum.yaml --force
step "summarize nucleatum" fuso annotate summarize --scope nucleatum
[ $SLOW = 1 ] && step "cluster nucleatum" fuso cluster --scope nucleatum --known data/phages/phages.fa
step "overview nucleatum" fuso plot overview --scope nucleatum
check_git "scope nucleatum (select, summarize, cluster, overview)" results/scopes/nucleatum

# 2. known phages (tracked)
step "taxmyphage" fuso known taxmyphage --summarize-only
step "bacphlip" fuso known bacphlip --summarize-only
step "imgvr" fuso known imgvr-classify
step "table" fuso known table
step "rbp extract" fuso rbp extract --min-aa 150 --anchor-baseplate
if [ $SLOW = 1 ]; then step "rbp cluster" fuso rbp cluster; fi
step "rbp plot" fuso plot rbp-clusters
check_git "known phages (taxMyPhage, BACPHLIP, IMG/VR, table, RBP)" results/known

# 3. regression scopes (not tracked): md5 lists
step "select repro_wide" fuso scope select --config config/scopes/repro_wide.yaml --force
check_md5 "scope repro_wide (select)" $EXP/repro_wide.md5
step "summarize repro_wide_split" fuso annotate summarize --scope repro_wide_split
[ $SLOW = 1 ] && step "cluster repro_wide_split" fuso cluster --scope repro_wide_split --known data/phages/phages.fa
if [ $SLOW = 1 ]; then check_md5 "scope repro_wide_split (summarize, cluster)" $EXP/repro_wide_split.md5
else md5sum --quiet -c <(grep -E "prophages|annotation_summary|cds.tsv|split_table" $EXP/repro_wide_split.md5) 2>/dev/null && echo "PASS   scope repro_wide_split (summarize only)" || { echo "FAIL   scope repro_wide_split (summarize only)"; FAIL=1; }; fi

# 4. global figures (not tracked)
step "genomad-qc" fuso plot genomad-qc
step "provirus-map" fuso plot provirus-map --species "Fusobacterium nucleatum"
check_md5 "global plots (genomad-qc, provirus-map PNG)" $EXP/global_plots.md5

git checkout -q -- results/scopes/nucleatum/scope_manifest.json 2>/dev/null
[ $FAIL = 0 ] && echo "ALL PASSED" || { echo "SOME CHECKS FAILED"; exit 1; }
