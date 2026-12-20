#!/usr/bin/env bash
# HLLE + van Albada grid study at Mach 6: name Nth Nr threads maxiters
cd "$(dirname "$0")/../runs"
for cfg in "grid_48 48 120 4 150000" "grid_192 192 480 20 150000"; do
  set -- $cfg; mkdir -p $1
  (cd $1; OMP_NUM_THREADS=$4 ../../bin/euler2d 6 $2 $3 2 1 $5 0 sol.dat > run.log 2>&1) &
done; wait
