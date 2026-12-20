#!/usr/bin/env bash
# HLLC jitter trace: 96x240, van Albada, char recon, 30000 its. name  "ENV=.. ENV=.." flux
cd "$(dirname "$0")/../runs"
go(){ n=$1; envs=$2; fl=$3; mkdir -p $n; (cd $n; env RECON=char $envs OMP_NUM_THREADS=3 ../../bin/euler2d_v3 6 96 240 2 $fl 30000 0 sol.dat > run.log 2>&1) & }
go tr_hllc ""  0
go tr_hlle ""  1
go tr_Ihlle "FLUXI=1" 0
go tr_Jhlle "FLUXJ=1" 0
for m in 1 2 4 8; do
  go tr_mboth$m "MASKI=$m MASKJ=$m" 0
  go tr_mI$m "MASKI=$m" 0
  go tr_mJ$m "MASKJ=$m" 0
done
wait
