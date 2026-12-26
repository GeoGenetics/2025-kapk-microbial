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
# Revise Tables 1, 2 and 6, add Tables 26, 27-30 and 32, and make Table 33 from the table-revisions archive.
# Tables 25 and 31 are copied as archived final files.
rev=$(realpath "$root/../table-revisions")
(cd "$rev" && sha256sum --quiet -c SHA256SUMS)
mkdir revised
(cd revised && REVISIONS="$rev" WORKBOOKS="$cache/corrected" ANALYSIS="$code/../../../../analysis" \
    python3 "$code/revisions/damage_logan.py" > log.txt &&
    REVISIONS="$rev" WORKBOOKS="$cache/corrected" python3 "$code/revisions/check_workbooks.py" >> log.txt &&
    python3 "$code/revisions/table30.py" "$RATES" tables/sup_tables_27-30.xlsx >> log.txt)
cp revised/tables/sup_table_{1,2,6}.xlsx corrected/
# Table 33 from the archived match-length results. The read and GTDB scans in
# ../rna-length/run are not rerun here; the per-run hits they wrote are.
cp -R "$rev/rna-length" rna
(cd rna/match-length-20261223 && mv match_length.tsv archived.tsv &&
    python3 "$code/../rna-length/run/summarize2.py" > summarize.log &&
    cmp match_length.tsv archived.tsv &&
    python3 "$code/../rna-length/table33.py" match_length.tsv targets.tsv gtdb.tsv \
        "$cache/revised/tables/sup_table_33.xlsx" > table33.log)
cp revised/tables/*.xlsx "$rev"/final/*.xlsx "$out/Tables/"
python3 "$code/revisions/table8_metrics.py" "$out/Tables/sup_table_8.xlsx" \
    "$code/../../../../analysis/source-data/synthetic-detection.tsv" >> revised/log.txt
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
# Last, give all workbooks one style. Data rows are copied unchanged; the
# unformatted workbooks in Tables are the ones the checks above compare.
python3 "$code/format_tables.py" "$out/Tables" "$out/Tables-formatted"
test "$(ls "$out/Tables-formatted"/*.xlsx | wc -l)" -eq 14
