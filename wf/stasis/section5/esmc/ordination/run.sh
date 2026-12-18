#!/usr/bin/env bash
set -euo pipefail
: "${G:?graph21}" "${H:?hyphy}" "${S:?precision/swaps}" "${TMALIGN:?TMalign binary}"
[[ "$(realpath ..)" == "$(realpath "$S")" ]]
export TMPDIR="$PWD" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 inputs.py "$G"
Rscript ordination.R
python3 plan.py
# The frozen additional ESM-C projections can be reused with the matching inputs.
# For regeneration use the same FP32 A100 environment and kapk_loader as the paired run.
if [[ ! -s extra-states.npz ]]; then
 python3 infer_extra.py ../../../ref-esm_models_esmc_sae.py ../../../atlas.safetensors
fi
python3 joint.py
python3 refs.py
sha256sum --quiet -c references.sha256
python3 contacts.py "$G" "$TMALIGN"
python3 followup.py "$G" "$H/editorial/HyPhy"
python3 geometry.py "$G"
python3 interface.py
python3 experimental.py
python3 codoncheck.py "$G"
python3 windows.py "$G"
python3 space_time.py "$G" "$H/verified-replays/data/Uboth.fa"
python3 overall.py "$G"
Rscript figures.R
