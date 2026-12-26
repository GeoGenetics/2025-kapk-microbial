#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD" TEMP="$PWD" TMP="$PWD"
bam=$(realpath "$1")
mode=$2
threads=$3
extra=()
if [[ ${4:-both} == outer ]];then extra+=(--forward-only);fi
"${METADMG_BIN:-metaDMG}" config --overwrite --config-file config.yaml --weight-type 1 \
    --metaDMG-cpp "$METADMG_CPP" --parallel-samples 1 --cores-per-sample "$threads" \
    --output-dir out --max-position 35 --min-similarity-score 0.90 \
    --damage-mode "$mode" --bayesian "${extra[@]}" "$bam"
"${METADMG_BIN:-metaDMG}" compute config.yaml
test -s "out/results/$(basename "$bam" .bam).results.parquet"
