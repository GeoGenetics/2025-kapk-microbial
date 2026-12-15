#!/usr/bin/env bash
# Usage: ./mapped-records.sh /path/to/ready.tsv > tables/mapped.tsv
# Manifest columns are library, coordinate BAM, index and optional additional columns.
set -euo pipefail
export LC_ALL=C TMPDIR="$PWD"
d=$(mktemp -d "$PWD/idx.XXXXXXXX")
trap 'rm -rf -- "$d"' EXIT
awk 'NR>1 {print $1"\t"$2}' recruitment/provenance.tsv | sort > "$d/ids"
while read -r lib bam idx unused; do
    case "$lib" in S13|S16|S17) ;; *) echo "Unexpected library $lib" >&2; exit 1 ;; esac
    test -s "$idx" && test -s "$bam"
    test ! -e "$d/$lib"
    ln -s "$bam" "$d/$lib.bam"
    ln -s "$idx" "$d/$lib.bam.bai"
    samtools idxstats "$d/$lib.bam" |
        awk 'NR==FNR{a[$1]=$2;next} $1 in a{if(a[$1]!=$2) exit 2;print $1"\t"$2"\t"$3}' "$d/ids" - |
        sort > "$d/$lib"
    cut -f1,2 "$d/$lib" | cmp - "$d/ids"
done < "$1"
for lib in S13 S16 S17; do test -s "$d/$lib"; done
printf 'contig\tbp\tS13\tS16\tS17\n'
paste "$d/S13" <(cut -f3 "$d/S16") <(cut -f3 "$d/S17")
