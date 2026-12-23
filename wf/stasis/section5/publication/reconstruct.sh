#!/usr/bin/env bash
# Rebuild from a read-only input directory into a new workspace.
# Usage: reconstruct.sh figure7-inputs workspace sup_table_32.xlsx
set -euo pipefail
code=$(cd "$(dirname "$0")" && pwd)
inputs=$(realpath "$1")
cmp "$code/figure-inputs.sha256" "$inputs/SHA256SUMS"
(cd "$inputs" && sha256sum --quiet -c SHA256SUMS)
mkdir "$2"
work=$(realpath "$2")
export TMPDIR="$work/tmp" MPLCONFIGDIR="$work/mpl" OPENBLAS_NUM_THREADS=1
mkdir "$TMPDIR" "$MPLCONFIGDIR"
cp -R "$inputs"/{structure,plot,toolik} "$work/"
cp "$code"/structure/*.py "$work/structure/"
cp "$code"/plot/* "$work/plot/"
cp "$code"/toolik.py "$work/toolik/"
# Fig. 7B shows the Logan runs marked in Supplementary Table 32.
python3 "$code/plot/logan_sites.py" "$3" "$work/plot/logan-sites.tsv"
python3 "$code/../../../binning/update_quality.py" "$inputs/plot/panel-A-tips.tsv" "$work/plot/panel-A-tips.tsv"
cd "$work/toolik"
python3 toolik.py
cd "$work/structure"
python3 candidates.py
python3 model_audit.py control
python3 matched.py
cmp expected.tsv matched.tsv
python3 model_audit.py audit consensus assembly
cd "$work/plot"
mkdir work
pids=()
for name in Mtr8 TyrRS MCM;do
    PYTHONPATH="${PYMOL_LIBS:-}:${PYTHONPATH:-}" LD_LIBRARY_PATH="${PYMOL_LD:-}:${LD_LIBRARY_PATH:-}" \
        python3 structure.py "$name" 1 >"work/$name.log" 2>&1 &
    pids+=("$!")
done
status=0
for pid in "${pids[@]}";do wait "$pid" || status=1;done
if ((status));then tail -n 12 work/*.log;exit 1;fi
bash border.sh
python3 layout.py
env -u LD_LIBRARY_PATH "${RSCRIPT:-Rscript}" --vanilla compose.R
python3 "$code/publish_models.py" "$work" "$work/proof"
