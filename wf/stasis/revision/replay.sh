#!/usr/bin/env bash
# Run in a new directory so that the original evidence is never overwritten.
set -euo pipefail
if [[ $# != 2 ]]; then
    echo "Usage: bash replay.sh extracted-data new-output-directory" >&2
    exit 2
fi
code=$(cd "$(dirname "$0")" && pwd)
inputs=$(cd "$1" && pwd)
mkdir "$2"
out=$(cd "$2" && pwd)
mkdir "$out/work"
export TMPDIR="$out/work" TEMP="$out/work" TMP="$out/work"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
"${PYTHON:-python3}" -B "$code/verify.py" "$inputs" > "$out/age-check.tsv"
cat "$out/age-check.tsv"
for group in fixed free; do
    series=both20
    if [[ $group == free ]]; then series=free20; fi
    export D="$out/$group"
    mkdir -p "$D/stats"
    ln -s "$inputs/clocks/$group/clock" "$D/clock"
    cp "$inputs/clocks/$group/models-$series.tsv" "$D/"
    if [[ $group == fixed ]]; then cp "$D/models-$series.tsv" "$D/models.tsv"; fi
    cd "$D"
    "${RSCRIPT:-Rscript}" --vanilla "$code/posterior.R" "$series"
    "${RSCRIPT:-Rscript}" --vanilla "$code/clock-pairs.R" "$D" "$series" "$D/joint"
    "${RSCRIPT:-Rscript}" --vanilla "$code/$group-events.R"
    awk -F '\t' 'NR>1 && $13!="TRUE" {bad=1} END{exit (bad || NR!=5)}' "stats/$series-convergence.tsv"
    awk -F '\t' '$10=="younger" {n++; if($35!="TRUE") bad=1} END{exit (bad || n!=2)}' joint/prior-posterior.tsv
done
