set -euo pipefail
python3 targets.py; /home/kbd606/.conda/envs/foldseek-cuda-build/bin/x86_64-conda-linux-gnu-g++ -std=c++17 -O3 -static-libstdc++ -static-libgcc scan.cpp -o scan
v=$(echo $PWD/../functional-bridge/tooling/sra*/bin/vdb-dump)
pids=()
while read -r a s l; do [ "$a" = run ] && continue; ( "$v" -f tab -C READ_LEN,READ /scratch/kbd606/kapk-8486-alk-rna/$a.sra | ./scan targets.tsv $s > $a.tsv 2> $a.log ) & pids+=($!); done < ../functional-bridge/RNA/cases.tsv
for p in "${pids[@]}"; do wait $p; done
cat *.log; python3 summarize.py
