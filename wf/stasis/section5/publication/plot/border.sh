set -eu
g++ -std=c++17 -O3 outline.cpp -o work/outline $(pkg-config --cflags --libs libpng)
for name in Mtr8 TyrRS MCM;do
 work/outline "$name.png" "work/$name-outlined.png" 3.9
done
