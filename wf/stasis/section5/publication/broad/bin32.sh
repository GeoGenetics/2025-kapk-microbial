#!/usr/bin/env bash
# Independent broad placement of the primary KapK genome.
set -euo pipefail
code=$(cd "$(dirname "$0")" && pwd)
inputs=$(realpath "$1")
run=$(realpath -m "$2")
threads=${3:-6}
cmp "$code/inputs.sha256" "$inputs/SHA256SUMS"
(cd "$inputs" && sha256sum --quiet -c SHA256SUMS)
export MPLBACKEND=Agg OMP_NUM_THREADS=1
python3 "$code/markers.py" "$inputs" "$run" --jobs "$threads" --bin32-only
bash "$code/infer.sh" "$run" "$threads"
python3 "$code/check_context.py" "$run"
python3 "$code/context_plot.py" "$run" "$run/panel.tsv" "$run/figure" --biomes "$code/biomes.tsv"
python3 "$code/compare.py" "$inputs" "$run" "$run/figure" --bin32-only
