#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD"
id=$1
g++ -std=c++17 -O2 target_placements.cpp -lhts -o select_bam
g++ -std=c++17 -O2 audit.cpp -lhts -o audit
samtools index "$id.placements.bam"
"$FRAGEM" reassign --bam "$id.placements.bam" --out weighted.bam --min-length 1 --min-identity-pct 92 --threads 8
samtools faidx --fai-idx confirmed.fa.fai confirmed.fa
./select_bam confirmed.fa weighted.bam selected.bam
./audit selected.bam > "$id.excluded.tsv"
if [[ -s "$id.excluded.tsv" ]];then
  cut -f1 "$id.excluded.tsv" > names
  samtools view -b -N ^names -o "$id.bam" selected.bam
else
  mv selected.bam "$id.bam"
fi
./audit "$id.bam" > after.tsv
test ! -s after.tsv
