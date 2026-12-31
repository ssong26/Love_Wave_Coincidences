# At most five coincidences of the fundamental Love-wave speeds of nearby two-layer profiles in an explicit parameter region

[![Verify](https://github.com/ssong26/Love_Wave_Coincidences/actions/workflows/verify.yml/badge.svg)](https://github.com/ssong26/Love_Wave_Coincidences/actions/workflows/verify.yml)

Siyuan Song. Paper: [`paper/love_coincidences.pdf`](paper/love_coincidences.pdf), source [`paper/love_coincidences.tex`](paper/love_coincidences.tex).
Problem: [Physics Commons PC-90966](https://openrsi.foundation/openrsi-physics/commons/p/PC-090966/), proposed by X. Zhang and Z. Cui.

## Result

Two elastic layers with squared shear speeds a < b < 1 and thicknesses h, l lie on a half-space with shear speed one; all densities are one. At how many frequencies can two such profiles have the same fundamental Love-wave speed?

**Theorem 1.** Let K be the set of profiles with 1/20 ≤ a ≤ 1/5, 1/4 ≤ b ≤ 1/2, 1/5 ≤ l/h ≤ 3/5. Every profile in K has a neighbourhood in which any two distinct profiles have equal fundamental speeds at no more than five frequencies, counted with multiplicity.

**Theorem 2.** Five is attained in K, by pairs that are arbitrarily close to each other.

So six frequencies determine a profile of K locally. The proofs are computer-assisted.

This is a partial result. It does not treat two profiles that are far apart, it gives no size of the neighbourhoods, and it says nothing about profiles that are not close to K. The question of PC-90966 remains open.

## Contents

| Folder | Content |
|---|---|
| `paper/` | the paper |
| `code/` | programs of the proof: `cover.cpp` and the files it uses (Section 4), `sweep.py` (runs all 1040 parts), `check_logs.py` (checks that the verified boxes tile K and that the recorded ranges fit the zero count), `five_certificate.py` (Section 5) |
| `logs/region/` | logs of the full run, one per part |
| `tests/` | `independent_points.py`: comparison with Arb at random points; `range.cpp`: division near the limits of double precision; `consistency.cpp`, `print_wronskians.cpp`: tools used during development |
| `second_check/` | a second check with other formulas, written in a separate session |
| `experiments/` | floating-point and high-precision experiments, not part of the proof |
| `outputs/` | outputs of the programs |
| `log.md` | work log |

## Reproduce

    pip install -r requirements.txt
    sh run_checks.sh                  # certificate of Theorem 2, check of the logs, three of the 1040 parts, random points; needs g++; one to two minutes

The full run took about 50 minutes on four cores:

    cd code && sh build.sh ../cover && python3 sweep.py ../cover ../new_logs 4 && python3 check_logs.py ../new_logs

`sweep.py` can be stopped and started again. The commands for the experiments are in `run_experiments.sh`.

The run used g++ 13.3 on Linux (x86-64). The rounding bounds assume IEEE double precision, so the code must not be compiled with `-ffast-math`.

## AI use and review status

The author asked an AI system to select the problem, chose to work on the local version, and chose to prove it first in an explicit parameter region. The selection, the mathematics, the programs, the literature search and the text were produced by Claude Opus 5.6 (Claude Code). The same model reviewed a working version in a separate session and three versions of the paper in new sessions. Codex (GPT-6.3 Astra Light) ran a stress test of the paper and the programs; its findings were corrected before the final run. The author has not checked the proofs, the programs or the text of this version. The full statement is in the paper. The paper has not been peer reviewed. The author takes responsibility for the content.

## Licence

Code (`code/`, `tests/`, `second_check/`, `experiments/`, scripts): Apache-2.0, see [`LICENSE`](LICENSE). Paper, logs and outputs: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
