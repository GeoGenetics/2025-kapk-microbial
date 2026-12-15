#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD"
"$AMBER_BIN" bin --contigs "$1" --bam S13.bam --bam S16.bam --bam S17.bam --threads 16 \
 --hmm "$MARKERS/auxiliary/checkm_markers_only.hmm" --bacteria-ms "$MARKERS/scripts/checkm_ms/bacteria.ms" \
 --archaea-ms "$MARKERS/scripts/checkm_ms/archaea.ms" --random-seed 3141 --encoder-seed 44 \
 --edge-mismatch-penalty --output bins
# A different bin number is acceptable only for an identical native partition.
for f in bins/bin_*.fa;do
  if grep '^>' "$f" | cut -d' ' -f1 | LC_ALL=C sort | cmp -s - <(grep '^>' target.fa | LC_ALL=C sort); then
    cp target.fa confirmed.fa
    echo "$f"
    exit 0
  fi
done
echo 'No exact native 489-contig partition' >&2
exit 1
