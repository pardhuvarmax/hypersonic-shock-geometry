#!/usr/bin/env bash
# Mach 6 cylinder runs: Nth Nr limiter flux offset name
export OMP_NUM_THREADS=12
cd "$(dirname "$0")/../runs"
while read -r nt nr lim flx off name; do
  mkdir -p "$name"; (cd "$name"; ../../bin/euler2d 6 $nt $nr $lim $flx 40000 $off sol.dat 2>&1 | tail -1; echo "$name $(tail -1 residual.log)")
done <<'CFG'
48 120 1 0 0 hllc_vl_48
48 120 1 1 0 hlle_vl_48
96 240 1 0 0 hllc_vl_96
96 240 1 1 0 hlle_vl_96
96 240 0 0 0 hllc_mm_96
96 240 3 0 0 hllc_sb_96
96 240 1 0 0.5 hllc_vl_96_off05
CFG
