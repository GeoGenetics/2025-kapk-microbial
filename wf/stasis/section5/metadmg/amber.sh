#!/usr/bin/env bash
# Independent authentication on the original MAG, without replacing the tree consensus.
set -euo pipefail
export TMPDIR="$PWD"
case "$1" in
  32) arm=O; libs=(119_50); sample=119_50; mq=30; extra=() ;;
  93) arm=U; libs=(S13 S16 S17); sample=pool; mq=0; extra=(--joint-genotype) ;;
  *) exit 2 ;;
esac
inputs=$(realpath "$2")
threads=$3
wf=$(dirname "$(realpath "$0")")/..
bash "$wf/bin/check.sh" "$arm" "$inputs/$arm.assembly.fa"
printf 'library\tsample\tbam\n' > manifest.tsv
for library in "${libs[@]}";do
  (cd "$inputs" && grep -F "  $library.bam" "$wf/assigned.sha256" | sha256sum -c -)
  ln -s "$inputs/$library.bam" "$library.bam"
  samtools index "$library.bam" "$library.bam.bai"
  printf '%s\t%s\t%s\n' "$library" "$sample" "$PWD/$library.bam" >> manifest.tsv
done
LD_LIBRARY_PATH="${AMBER_LIB:-}:${LD_LIBRARY_PATH:-}" "${AMBER_POLISH:-amber}" deconvolve \
  --contigs "$inputs/$arm.assembly.fa" --bam-list manifest.tsv --min-zp .9 --zp-ladder .9 \
  --min-mapq "$mq" --min-baseq 20 --min-length 30 --pair-ends \
  --consensus-min-depth 3 --consensus-channel all --mixed-mask .2,5 \
  --fixed-damage --write-damage-profile --no-harmonize --strict-channels \
  --leave-one-site-out --no-length-model --fix-classifier-strand --shared-background \
  --damage-genotype --genotype-folds 10 --genotype-posterior .99 --interior-veto raw-ctga \
  --genotype-oxidation --independent-damage "${extra[@]}" --threads "$threads" --output auth
test -s auth/complete.tsv
mkdir models
for library in "${libs[@]}"; do
  for file in damage_model interior_damage damage_profile; do
    cp "auth/libraries/$library/level_0/calls/$file.tsv" "models/$library.$file.tsv"
  done
done
