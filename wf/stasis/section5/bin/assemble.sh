#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD"
megahit --version 2>&1 | grep -F '1.2.9'
if [[ $1 == U ]]; then
  sha256sum -c "$(dirname "$0")/../unmerged.sha256"
  reads=(-1 S13.R1.fq.gz,S16.R1.fq.gz,S17.R1.fq.gz -2 S13.R2.fq.gz,S16.R2.fq.gz,S17.R2.fq.gz)
else
  reads=(-r 3e3ce8e9f7.derep.fq.gz)
fi
megahit --presets meta-sensitive --min-contig-len 500 --disconnect-ratio 0.3 --prune-level 3 -m 0.9 -t 24 -o assembly "${reads[@]}"
python3 - <<'PY'
import json
a=json.load(open("assembly/options.json"))
for k in ["out_dir","temp_dir","pe1","pe2","se","pe12"]: del a[k]
if a != json.load(open("megahit.json")): raise SystemExit("MEGAHIT settings differ")
PY
