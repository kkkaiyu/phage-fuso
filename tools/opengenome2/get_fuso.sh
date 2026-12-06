#!/bin/bash
set -o pipefail
cd /mnt/d/work/phage
B=https://huggingface.co/datasets/arcinstitute/opengenome2/resolve/main/fasta/gtdb_v220
for f in v214/batch1.tar v214/batch2.tar v214/batch3.tar v220_update.tar; do
  tag=out/.done_$(basename $f)
  [ -e $tag ] && { echo "skip $f"; continue; }
  echo "start $f $(date)"
  if curl -fsSL --retry 5 --retry-delay 5 $B/$f \
     | tar -x --wildcards --no-anchored -T out/fuso_members.txt -C ref/gtdb_fuso; then
    touch $tag; echo "done $f $(date)"
  else
    echo "FAILED $f $(date)"
  fi
done
