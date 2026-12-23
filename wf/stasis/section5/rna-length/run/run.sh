# The search as run for Table 33, from a directory beside functional-bridge/ and
# hyphy/. READS holds the five Toolik .sra files, GTDBTK_DATA_PATH the GTDB-Tk
# reference data. summarize.py was the first version; summarize2.py wrote the
# archived match_length.tsv.
set -euo pipefail
python3 targets.py; "${CXX:-g++}" -std=c++17 -O3 -static-libstdc++ -static-libgcc scan.cpp -o scan
v=$(echo $PWD/../functional-bridge/tooling/sra*/bin/vdb-dump)
pids=()
while read -r a s l; do [ "$a" = run ] && continue; ( "$v" -f tab -C READ_LEN,READ "$READS/$a.sra" | ./scan targets.tsv $s > $a.tsv 2> $a.log ) & pids+=($!); done < ../functional-bridge/RNA/cases.tsv
for p in "${pids[@]}"; do wait $p; done
cat *.log; python3 summarize2.py
python3 gtdb.py
