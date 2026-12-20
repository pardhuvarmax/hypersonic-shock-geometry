#!/usr/bin/env bash
# 96x240, 20000 its, limiter frozen after iteration 12000: name limiter flux freeze_it
cd "$(dirname "$0")/../runs"
for cfg in "frz_ctrl_hlle_vl 1 1 0" "frz_hlle_vl 1 1 12000" "frz_hllc_vl 1 0 12000" "frz_hlle_mm 0 1 12000" "frz_hllc_mm 0 0 12000"; do
  set -- $cfg; mkdir -p $1
  (cd $1; OMP_NUM_THREADS=4 ../../bin/euler2d 6 96 240 $2 $3 20000 0 sol.dat $4 >/dev/null 2>&1) &
done; wait
