#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD"
id=32
if [[ $1 == U ]];then id=93;fi
samtools faidx --fai-idx local.fai -n 80 -r "$(dirname "$0")/../bin$id.ids" "$2" > target.fa
check.sh "$1" target.fa
