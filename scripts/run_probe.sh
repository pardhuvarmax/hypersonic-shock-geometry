#!/usr/bin/env bash
# 96x240, 20000 its: name limiter flux
cd "$(dirname "$0")/../runs"
for cfg in "probe_hlle_vl 1 1" "probe_hllc_vl 1 0" "probe_hlle_mm 0 1" "probe_hllc_mm 0 0"; do
  set -- $cfg; mkdir -p $1
  (cd $1; OMP_NUM_THREADS=6 ../../bin/euler2d 6 96 240 $2 $3 20000 0 sol.dat >/dev/null 2>&1) &
done; wait
