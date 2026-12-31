#!/bin/sh
# Experiments of Section 6.2 (not part of the proof). About ten minutes on four cores.
# The three searches stop after a fixed time, so their counts depend on the machine.
set -e
cd "$(dirname "$0")"; R=$PWD; T=$(mktemp -d); export PYTHONDONTWRITEBYTECODE=1
python3 experiments/condition_grid.py 1000 > outputs/condition_grid.txt
for f in tangent walk match4; do g++ -O3 -march=native -std=gnu++17 experiments/$f.cpp -o "$T/$f" -lquadmath; done
for f in h ht; do g++ -O2 -march=native -ffp-contract=off -std=gnu++17 -DDEG=5 -Icode second_check/$f.cpp -o "$T/$f"; done
"$T/tangent" 1 45 > "$T/t1"; "$T/tangent" 2 45 > "$T/t2"
cat "$T/t1" "$T/t2" | grep -v '^n=\|HIT' > "$T/seeds"; cat "$T/t1" "$T/t2" | grep '^n=\|HIT' > outputs/search_tangent.txt
"$T/walk" 1 40 "$T/seeds" > outputs/search_walk.txt
(cd "$T"; ./match4 1 45; ./match4 2 45) > outputs/search_match4.txt
(python3 second_check/cmp.py "$T/h" 0 300; python3 second_check/cmp.py "$T/h" 300 700) > outputs/second_check_cells.txt
python3 second_check/cmpt.py 100 "$T/ht" > outputs/second_check_tail.txt
python3 second_check/zeros.py logs/region > outputs/second_check_zeros.txt
