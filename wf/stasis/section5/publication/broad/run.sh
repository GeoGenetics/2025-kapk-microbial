#!/usr/bin/env bash
# Use a new directory and an independently checksummed input panel.
set -euo pipefail
code=$(cd "$(dirname "$0")" && pwd)
inputs=$(realpath "$1")
run=$(realpath -m "$2")
threads=${3:-8}
cmp "$code/inputs.sha256" "$inputs/SHA256SUMS"
for prog in python3 prodigal hmmconvert hmmstat hmmsearch mafft bmge iqtree3 FastTree; do command -v "$prog" >/dev/null || { echo "Missing $prog" >&2; exit 1; };done
export MPLBACKEND=Agg
(cd "$inputs" && sha256sum --quiet -c SHA256SUMS)
export OMP_NUM_THREADS=1
python3 "$code/markers.py" "$inputs" "$run" --jobs "$threads"
cp "$inputs/panel.tsv" "$run/"
bash "$code/infer.sh" "$run" "$threads"
python3 "$code/check_context.py" "$run"
python3 "$code/context_plot.py" "$run" "$run/panel.tsv" "$run/figure"
python3 "$code/compare.py" "$inputs" "$run" "$run/figure"
python3 "$code/bin_sites.py" "$run"
if [[ -n ${4:-} ]]; then
    python3 "$code/quartets.py" "$inputs" "$run" "$4" "$run/figure"
fi
