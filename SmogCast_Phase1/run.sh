#!/bin/sh
# Build, check against both reference files, then time each tier 5 times.
set -e
gcc -O2 -std=c11 -Wall -o serial serial.c -lm
./serial 120 32 mine_S.txt
python3 compare.py reference/ref_S_n120_M32.txt mine_S.txt
./serial 480 4 mine_M.txt
python3 compare.py reference/ref_M_n480_M4.txt mine_M.txt
gcc --version | head -n 1
lscpu | grep "Model name"
for r in 1 2 3 4 5; do ./serial 120 32 mine_S.txt; done
for r in 1 2 3 4 5; do ./serial 480 4 mine_M.txt; done
