#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD"
id=$1
if [[ $id == S16 ]];then
  samtools merge -@ 3 -o "$id.placements.bam" part.{0..7}.bam
else
  cp part.0.bam "$id.placements.bam"
fi
samtools view -b -F 2308 -o "$id.bam" "$id.placements.bam"
samtools index "$id.bam"
samtools quickcheck "$id.bam" "$id.placements.bam"
