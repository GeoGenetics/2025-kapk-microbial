#!/usr/bin/env bash
# Run from analysis/. Use a separate output directory for each invocation.
set -euo pipefail
export LC_ALL=C.UTF-8 PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
code=$(cd "$(dirname "$0")/../../wf/stasis/section5" && pwd)
pub="$code/publication"
mode=${1:?Use unpack, verify, estimates, figure, supplement, context or all}
inputs=$(realpath "${2:?Input directory required}")
dest=${3:-}
case "$mode" in
    verify|estimates|figure|supplement|context|all|unpack) ;;
    *) echo "Unknown step: $mode" >&2; exit 2 ;;
esac
test -z "${PYTHONOPTIMIZE:-}" || { echo "Python assertions are required." >&2; exit 1; }
if [[ "$mode" != verify ]]; then
    mkdir "${dest:?Supply a new output directory}"
    dest=$(realpath "$dest")
fi
if [[ "$mode" == unpack ]]; then
    (cd "$inputs"; sha256sum --quiet -c "$pub/archives.sha256")
    while read -r _ file; do
        tar --no-same-owner -xzf "$inputs/$file" -C "$dest"
    done < "$pub/archives.sha256"
    inputs="$dest"
fi
if [[ "$mode" == verify || "$mode" == unpack || "$mode" == all ]]; then
    (cd "$inputs"; sha256sum --quiet -c "$pub/analyses.sha256")
    for pair in figure7:figure-inputs.sha256 marker-phylogeny:broad/inputs.sha256 supplement-inputs:supplement-inputs.sha256 table-revisions:revisions/inputs.sha256; do
        (cd "$inputs/${pair%:*}"; cmp SHA256SUMS "$pub/${pair#*:}"; sha256sum --quiet -c SHA256SUMS)
    done
    python3 "$pub/check_inputs.py" "$inputs"
    if [[ "$mode" != all ]]; then exit 0; fi
fi
export TMPDIR="$dest/tmp" MPLCONFIGDIR="$dest/mpl" MAFFT_TMPDIR="$dest/tmp"
mkdir "$TMPDIR" "$MPLCONFIGDIR"
analyses="$inputs/analyses"
if [[ "$mode" == estimates || "$mode" == all ]]; then
    (cd "$inputs"; sha256sum --quiet -c "$pub/analyses.sha256")
    python3 "$code/dating/replay.py" "$analyses" "$dest/Clock.tsv" "$dest/Rate-probability.tsv"
    cmp "$inputs/expected/Clock.tsv" "$dest/Clock.tsv"
    python3 "$code/dating/topology.py" "$analyses"
    python3 "$code/esmc/replay.py" "$analyses/eco" "$dest/contrasts.tsv"
    python3 "$code/esmc/length.py" "$analyses/eco" "$dest/length-check.tsv"
    python3 "$code/hyphy/compare.py" "$analyses/HyPhy" "$analyses/eco/contrasts.tsv" "$dest/HyPhy-ESMC.tsv"
fi
if [[ "$mode" == figure || "$mode" == all ]]; then
    bash "$pub/reconstruct.sh" "$inputs/figure7" "$dest/figure" \
        "$inputs/table-revisions/tables-20261222/sup_table_32.xlsx"
    fig="$dest/figure/proof"
    python3 "$pub/structure/verify_display.py" "$fig" "$dest/figure/structure/predictions" "$analyses/source.fa"
    python3 "$pub/palette/check_render.py" "$dest/figure" "$dest/Rendered-sites.tsv"
    python3 "$pub/../../../binning/update_quality.py" "$inputs/expected/Tree-order.tsv" "$dest/Tree-order.tsv"
    cmp "$dest/Tree-order.tsv" "$fig/Tree-order.tsv"
    for table in Tree-identity Figure-sites Highlighted-residues; do
        cmp -s "$inputs/expected/$table.tsv" "$fig/$table.tsv" ||
            python3 "$pub/same_table.py" "$inputs/expected/$table.tsv" "$fig/$table.tsv"
    done
    # The submitted PDF was converted from the SVG with rsvg-convert, which draws text
    # slightly differently from R's cairo_pdf. Do the same here.
    cp "$fig/Figure-7.svg" "$dest/Figure-7.svg"
    rsvg-convert -f pdf -o "$dest/Figure-7.pdf" "$dest/Figure-7.svg"
fi
if [[ "$mode" == supplement || "$mode" == all ]]; then
    # Table 30 needs the rate probabilities from the clock chains.
    test -s "$dest/Rate-probability.tsv" ||
        python3 "$code/dating/replay.py" "$analyses" "$dest/Clock.tsv" "$dest/Rate-probability.tsv"
    RATES="$dest/Rate-probability.tsv" bash "$pub/supplement.sh" "$inputs/supplement-inputs" "$dest/supplement" "$dest/render"
fi
if [[ "$mode" == context ]]; then
    bash "$pub/broad/bin32.sh" "$inputs/marker-phylogeny" "$dest/markers" "${JOBS:-6}"
    python3 "$pub/broad/package_bin32.py" "$dest/markers" "$dest/phylogeny"
fi
