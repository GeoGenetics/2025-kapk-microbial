#!/usr/bin/env bash
# Focused regression for the frozen input set. Usage: check-recruitment.sh INPUTS OUTPUT/recruitment
set -euo pipefail
export LC_ALL=C
input=$(realpath "$1")
cd "$2"
awk -F '\t' '
 NR==2 {ok=($1==90 && $3==1771022 && $4==824458 && $8==383568 && $9==574 && $10==414041)}
 NR==3 {ok=ok && $1==92 && $9==571}
 NR==4 {ok=ok && $1==95 && $9==513}
 END{exit !(NR==4 && ok)}' summary.tsv
awk -F '\t' '
 $1=="k119_180625" && $13=="review" && $11==492 {locus++}
 $1=="k119_49380" && $3=="bin_112" && $13=="other_bin" {excluded++}
 $13=="review" && $3!="below_cutoff" && $3!="unbinned" {bad++}
 END{exit !(locus==1 && excluded==1 && !bad)}' candidates.tsv
awk -F '\t' 'NR>1 {n++;b+=$2;seen[$1]++} END{exit !(n==1063 && length(seen)==1063 && b==1280548)}' provenance.tsv
# Compare every emitted sequence against the original pooled assembly.
awk 'FNR==NR {if(FNR>1) wanted[$1]=1;next}
     /^>/ {id=substr($1,2);if(id in wanted) print id;next}
     id in wanted {print}' provenance.tsv "$input/pool.fa" |
awk '/^k119_/ {if(id)print id,s;id=$1;s="";next} {s=s $0} END{print id,s}' |
sort | cmp - <(awk '/^>/ {if(id)print id,s;id=substr($1,2);s="";next} {s=s $0} END{print id,s}' KapK-Long-pool.exploratory.fa | sort)
echo "Verified 1,063 pooled sequences, interval recovery and exclusion of the alternate bin."
