#!/usr/bin/env bash
# Run in a new directory. No source BAM, MAG, or manuscript workbook is modified.
set -euo pipefail
code=$(dirname "$(realpath "$0")")
inputs=$(realpath "$1")
out=$(realpath -m "$2")
export METADMG_CPP=$(realpath "${METADMG_CPP:?set METADMG_CPP}")
mkdir "$out"
cd "$out"
export TMPDIR="$PWD" TEMP="$PWD" TMP="$PWD"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 JAX_PLATFORM_NAME=cpu NUMBA_NUM_THREADS=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
(cd "$inputs" && sha256sum -c "$code/../assigned.sha256")
mkdir auth fits
# The global and local fits use the unaltered MD tags from the assigned alignments.
prepare(){
  local id=$1 arm lib
  local -a libs files
  if [[ $id == 32 ]];then arm=O;libs=(119_50);else arm=U;libs=(S13 S16 S17);fi
  for lib in "${libs[@]}";do files+=("$inputs/$lib.bam");done
  bash "$code/../bin/check.sh" "$arm" "$inputs/$arm.assembly.fa"
  cp "$inputs/$arm.assembly.fa" "ref$id.fa"
  python3 "$code/prepare.py" "ref$id.fa" "$code/../bin$id.ids" "bin_$id.unsorted.bam" "${files[@]}"
  samtools faidx "ref$id.fa"
  samtools calmd -b "bin_$id.unsorted.bam" "ref$id.fa" >/dev/null 2>"calmd$id.log"
  test ! -s "calmd$id.log"
  samtools sort -n -@ 4 -m 256M -o "bin_$id.bam" "bin_$id.unsorted.bam"
  samtools quickcheck "bin_$id.bam"
}
for id in 32 93;do
  mkdir "auth/$id"
  (cd "auth/$id";bash "$code/amber.sh" "$id" "$inputs" "${AMBER_THREADS:-8}") >"auth/$id/run.log" 2>&1 &
  amber_pids+=($!)
  (prepare "$id") >"prep$id.log" 2>&1 &
  prep_pids+=($!)
done
rc=0
for pid in "${prep_pids[@]}";do wait "$pid" || rc=1;done
if [[ $rc == 0 ]];then
  while read -r id mode ends;do
    dir="fits/$id-$mode"
    [[ $ends != outer ]] || dir+=-outer
    mkdir "$dir"
    cores=1
    [[ $mode == global ]] || cores=${FIT_THREADS:-6}
    (
      cd "$dir"
      start=$SECONDS
      "${METADMG_BIN:-metaDMG}" --version > version.txt 2>\--version > version.txt1
      grep -Fq '0.38.0' version.txt
      bash "$code/fit.sh" "$out/bin_$id.bam" "$mode" "$cores" "$ends"
      echo "$id $mode $((SECONDS-start)) seconds" > runtime
    ) > "$dir/log" 2>&1 &
    fit_pids+=($!)
  done < "$code/cases.tsv"
  for pid in "${fit_pids[@]}";do wait "$pid" || rc=1;done
fi
for pid in "${amber_pids[@]}";do wait "$pid" || rc=1;done
exit "$rc"
