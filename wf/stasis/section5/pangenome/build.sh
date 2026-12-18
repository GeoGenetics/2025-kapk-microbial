#!/usr/bin/env bash
# Run in a new, empty work directory. All inputs are read-only.
set -euo pipefail
code=$(cd "$(dirname "$0")" && pwd)
data=$(cd "${1:?provide a directory containing genomes/ and pangenomegraphengine.py}" && pwd)
threads=${2:-8}
[[ "$threads" =~ ^[1-9][0-9]*$ ]]
mkdir scratch calls logs
export TMPDIR="$PWD/scratch" TMP="$PWD/scratch" TEMP="$PWD/scratch" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
cp "$data/pangenomegraphengine.py" .
sha256sum -c "$code/engine.sha256"
cp "$code/catalog.tsv" .
python3 "$code/prepare.py" "$data"
tail -n +2 catalog.tsv | cut -f1 | xargs -P "$threads" -n1 bash -euc '
  prodigal -q -p meta -i "inputs/$1.fa" -f gff -o "calls/$1.gff" -a "calls/$1.faa" 2>"logs/$1.log"
' _
python3 "$code/proteins.py" focal
diamond makedb --in focal.faa -d focal --threads "$threads" >logs/db 2>&1
diamond blastp -d focal -q focal.faa -o all.tsv -f 6 -k 0 --threads "$threads" -e 1e-5 --sensitive --masking 0 >logs/blast 2>&1
python3 "$code/cluster.py"
mcl U.abc --abc -I 2 -te "$threads" -o U.mcl >logs/mcl 2>&1
python3 "$code/graph.py" U 1 1 3 >logs/graph 2>&1
tail -1 logs/graph
