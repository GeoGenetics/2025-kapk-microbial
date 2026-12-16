#!/usr/bin/env bash
# Run in a new task directory with target.fa and one assigned BAM per library.
set -euo pipefail
case "$1" in
  O) sample=119_50; libs=(119_50); extra=(); mapq=30 ;;
  U|X) sample=pool; libs=(S13 S16 S17); extra=("${libs[@]}"); mapq=0 ;;
  *) exit 2 ;;
esac
export TMPDIR="$PWD"
printf 'library\tsample\tbam\n' > manifest.tsv
for id in "${libs[@]}"; do
  samtools index "$id.bam" "$id.bam.bai"
  printf '%s\t%s\t%s\n' "$id" "$sample" "$PWD/$id.bam" >> manifest.tsv
done
LD_LIBRARY_PATH="${AMBER_LIB:-}:${LD_LIBRARY_PATH:-}" "${AMBER_POLISH:-amber}" deconvolve \
  --contigs target.fa --bam-list manifest.tsv --min-zp .9 --zp-ladder .9 \
  --min-mapq "$mapq" --min-baseq 20 --min-length 30 --pair-ends \
  --consensus-min-depth 3 --consensus-channel all --mixed-mask .2,5 \
  --fixed-damage --write-damage-profile --no-harmonize --strict-channels \
  --leave-one-site-out --no-length-model --fix-classifier-strand --shared-background \
  --damage-genotype --genotype-folds 10 --genotype-posterior .99 --interior-veto raw-ctga \
  --genotype-oxidation --threads 16 --output polished
./recover "$PWD/polished" "$sample" "$PWD/target.fa" \
  "$PWD/polished/samples/$sample/${sample}_masked.fa" "${extra[@]}" > summary.tsv
if [[ -f "polished/samples/$sample/mixed_library_recovery.tsv" ]]; then
  cmp callable.fa "polished/samples/$sample/${sample}_masked.fa"
  cp "polished/samples/$sample/${sample}_strict_masked.fa" strict.fa
  cp "polished/samples/$sample/mixed_library_recovery.tsv" mixed_library_recovery.tsv
  sha256sum target.fa callable.fa annotation.fa strict.fa mixed_library_recovery.tsv > sha256.txt
else
  sha256sum target.fa callable.fa annotation.fa > sha256.txt
fi
