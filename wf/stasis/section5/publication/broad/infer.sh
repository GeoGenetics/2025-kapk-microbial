#!/usr/bin/env bash
set -euo pipefail
cd "$1"
threads=${2:-8}
iqtree3 -s trimmed.faa -st AA -m LG+F+R10 -seed 1719 -T "$threads" -keep-ident -B 1000 --alrt 1000 --prefix broad
