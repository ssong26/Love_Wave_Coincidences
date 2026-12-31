#!/bin/sh
# Theorem 2, consistency of the logs of Theorem 1, three of the 1040 parts, and random points. The full run is described in README.md.
set -e
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
T=$(mktemp -d)
python3 code/five_certificate.py
python3 code/check_logs.py logs/region
g++ -O2 -std=gnu++17 -Icode tests/range.cpp -o "$T/range"
"$T/range" | tail -n 1 | grep PASSED
(cd code && sh build.sh "$T/cover")
part() { "$T/cover" "$@" 1 "$T/log$1$3$5" 30 600 | tail -n 1 | tee "$T/r"; grep -q '^VERIFIED' "$T/r"; }
part 0.05 0.056 0.25 0.275 0.2 0.23
part 0.11 0.123 0.35 0.375 0.35 0.4
part 0.185 0.2 0.475 0.5 0.53 0.6
python3 tests/independent_points.py logs/region 10 5 | tee "$T/ip.txt"
grep -q 'points bad: 0' "$T/ip.txt"
echo ALL CHECKS PASSED
