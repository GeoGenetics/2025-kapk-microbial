#!/usr/bin/env bash
# Run in the private figure package. Bin_32 is always skani's reference.
set -euo pipefail
export LC_ALL=C TMPDIR="$PWD"
[[ "$(skani --version)" == "skani 0.2.2" ]]
awk -F '\t' '{print $2"  genomes/"$1".fa"}' inputs/ani-hashes.tsv | sha256sum --quiet -c -
awk -F '\t' '$1!="original" {print "genomes/"$1".fa"}' inputs/ani-hashes.tsv | sort > query-list.txt
test "$(wc -l < query-list.txt)" -eq 18
skani dist -t 4 -r genomes/original.fa --ql query-list.txt -o replay-ani.tsv
diff -u <(sort inputs/ani.tsv) <(sort replay-ani.tsv)
