#!/usr/bin/env bash
# Optional GPU run after generating matched/*.a3m. Use a new target for each run.
set -euo pipefail
arm=${1:?choose Mtr8_consensus, Mtr8_assembly or single}
target=${2:?choose a new output directory}
: "${COLABFOLD_DATA:?set COLABFOLD_DATA to the installed parameter directory}"
case "$arm" in
  Mtr8_assembly|Mtr8_consensus) opts=(--model-type alphafold2_multimer_v3 --rank multimer --max-msa 256:512) ;;
  single) opts=(--model-type alphafold2_ptm --rank plddt) ;;
  *) exit 2 ;;
esac
test -d "matched/$arm"
mkdir "$target"
colabfold_batch "matched/$arm" "$target" --data "$COLABFOLD_DATA" \
    --num-models 5 --num-recycle 3 --random-seed 0 --model-order 1,2,3,4,5 "${opts[@]}"
