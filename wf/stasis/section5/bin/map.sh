#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD"
args=()
if [[ $4 != 0 ]];then args=(-s "$3" -u "$4");fi
bowtie2 -p 8 "${args[@]}" -k 1000 -X "$(cat idx/span)" --end-to-end -N 1 -D 15 -R 2 -L 22 \
 -i S,1,1.15 --np 1 --mp 1,1 --rdg 0,1 --rfg 0,1 --score-min L,0,-0.1 --no-unal \
 -x idx/ref -1 "$1.R1.fq.gz" -2 "$1.R2.fq.gz" | samtools sort -@ 2 -m 1G -o "part.$2.bam"
