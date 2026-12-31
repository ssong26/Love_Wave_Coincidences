#!/bin/sh
# usage: build.sh OUT [DEG] ; no -ffast-math: rounding bounds assume IEEE arithmetic
set -e
F="-O3 -march=native -ffp-contract=off -std=gnu++17 -DDEG=${2:-5}"
T=$(mktemp -d)
g++ $F -c core_unit.cpp -o $T/d.o & g++ $F -c tail_unit.cpp -o $T/t.o & g++ $F -pthread -c cover.cpp -o $T/c.o & wait
g++ -pthread $T/*.o -o $1
