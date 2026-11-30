#!/bin/bash
cd /data1/Kai/phage-fuso
for f in input/split/*.fa; do
  id=$(basename "$f" .fa | sed 's/^phages\.part_//')
  if [ -s out/pharokka/$id/$id.gbk ]; then echo "skip $id"; continue; fi
  pharokka run -i "$f" -o out/pharokka/$id -d db/pharokka_db -t 16 -p $id -f \
    > out/pharokka/$id.log 2>&1 || echo "FAILED $id"
done
echo "all done"
