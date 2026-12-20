#!/usr/bin/env bash
# 192x480 HLLE+van Albada: name offset threads iters
cd "$(dirname "$0")/../runs"
for cfg in "p192_off00 0 12 40000" "p192_off025 0.25 6 60000" "p192_off05 0.5 6 60000"; do
  set -- $cfg; mkdir -p $1
  (cd $1; PROBE_I=5 PROBE_J=161 OMP_NUM_THREADS=$3 ../../bin/euler2d 6 192 480 2 1 $4 $2 sol.dat > run.log 2>&1) &
done; wait
