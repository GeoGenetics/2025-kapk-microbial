#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD"
id=$1
echo "1eb3555cd02c2c32f58a69f99b39045e4912db7b0bc90cf12cf30dc868c93fe5  $FQDUP" | sha256sum -c -
echo "e7fc77b894acb27d56c3a769d397d87b0db0eeace33827b663b00489bd236d32  $FASTP" | sha256sum -c -
for lane in 1 2 3 4; do
  "$FASTP" -i "$id"_L00"$lane"_R1_001.fastq.gz -I "$id"_L00"$lane"_R2_001.fastq.gz \
   -o r1-$lane.fq.gz -O r2-$lane.fq.gz --detect_adapter_for_pe --length_required 20 \
   --cut_tail --cut_tail_mean_quality 15 -g --poly_g_min_len 10 -w 8 -j $lane.json -h $lane.html
done
"$FQDUP" merge -1 r1-1.fq.gz,r1-2.fq.gz,r1-3.fq.gz,r1-4.fq.gz \
 -2 r2-1.fq.gz,r2-2.fq.gz,r2-3.fq.gz,r2-4.fq.gz -o merged.fq.gz \
 --r1-out "$id.R1.fq.gz" --r2-out "$id.R2.fq.gz" --orphan-out orphan.fq.gz \
 --json merge.json --damage-out damage.json --subst-out subst.tsv \
 --min-overlap 11 --max-mm-rate 0.08 --min-length 16 --min-entropy 0.0 --library-type ds --strict-library-type -p 8
