#!/usr/bin/env bash
# The source is a frozen project input directory. Never edit it in place.
set -euo pipefail
code=$(cd "$(dirname "$0")" && pwd)
root=$(realpath "$1")
cmp "$code/supplement-inputs.sha256" "$root/SHA256SUMS"
python3 -c 'import sys; sys.exit(int(not __debug__))'
(cd "$root" && sha256sum --quiet -c SHA256SUMS)
export root input="$root/inputs/supplementary-tables-20261219" sec="$root/outputs/Section5-20261218"
mkdir "$2" "$3"
out=$(realpath "$2")
cache=$(realpath "$3")
export out cache TMPDIR="$cache/tmp" OPENBLAS_NUM_THREADS=1
mkdir -p "$out"/{Tables,Extended-Data,Supplementary-Data,Verification} "$cache"/{tmp,corrected,rows,render}
cd "$cache"
python3 "$code/prepare.py"
python3 "$code/../../../binning/check_catalogue.py" "$code/../../../binning/catalogue.tsv" corrected/sup_table_7.xlsx
python3 "$code/inline.py"
# Build the panels from the same five inputs as the main figure workflow.
(
    cd "$root/../figure7"
    grep '  toolik/' "$code/figure-inputs.sha256" | sha256sum --quiet -c -
    cp -R toolik "$cache/toolik"
)
(cd "$cache/toolik" && python3 "$code/toolik.py")
python3 "$code/figures.py"
python3 "$code/extract.py" > "$out/Verification/worksheet-counts.tsv"
python3 "$code/tables.py" "$cache/rows" "$cache/render" --jobs "${JOBS:-6}"
python3 "$code/collect.py"
cp "$code/package-note.txt" "$out/README.txt"
python3 "$code/check.py" "$out"
