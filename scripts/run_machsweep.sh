#!/usr/bin/env bash
# Steady Mach sweep, 96x240, HLLE (flux 1) + van Albada (2), primitive reconstruction, local time stepping, up to 60000 iterations. One thread each.
cd "$(dirname "$0")/../runs"
for M in 4 5 6 7 8 10 12 14 16 18 20; do mkdir -p ms_M$M; (cd ms_M$M; env OMP_NUM_THREADS=1 ../../bin/euler2d_v6 $M 96 240 2 1 60000 0 sol.dat > run.log 2>&1) & done
wait
