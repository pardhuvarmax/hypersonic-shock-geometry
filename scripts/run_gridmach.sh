#!/usr/bin/env bash
# (a) Grid study away from Mach 6: M = 10, 12, 20 at 48x120 and 96x240, M = 10 at 192x480.
# (b) Eight-offset ensemble at Mach 6, 96x240: radial grid shifted by k/8 cell, k = 0..7.
# HLLE (1) + van Albada (2), one thread per run. usage: scripts/run_gridmach.sh [parallel jobs]
cd "$(dirname "$0")/../runs"
run(){ mkdir -p $1; (cd $1; OMP_NUM_THREADS=1 ../../bin/euler2d $2 $3 $4 2 1 $5 $6 sol.dat > run.log 2>&1); }
export -f run
{ for M in 10 12 20; do echo gm_M${M}_48 $M 48 120 150000 0; echo gm_M${M}_96 $M 96 240 150000 0; done
  for k in 0 1 2 3 4 5 6 7; do echo off8_$k 6 96 240 $((k<4 && k>0 ? 80000 : 50000)) $(python3 -c "print($k/8)"); done
  echo gm_M10_192 10 192 480 60000 0; } | xargs -P${1:-1} -L1 bash -c 'run "$@"' _
