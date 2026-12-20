#!/usr/bin/env bash
# HLLC jitter trace, part 2: shear-wave diffusion (SHEAR*) and HLLE<->HLLC blend (EPS*), 96x240, van Albada, char recon, 30000 its
cd "$(dirname "$0")/../runs"
go(){ n=$1; envs=$2; mkdir -p $n; (cd $n; env RECON=char $envs OMP_NUM_THREADS=2 ../../bin/euler2d_v3 6 96 240 2 0 30000 0 sol.dat > run.log 2>&1) & }
go tr_shI  "SHEARI=1"
go tr_shJ  "SHEARJ=1"
go tr_shIJ "SHEARI=1 SHEARJ=1"
for e in 0.25 0.5 0.75; do
  go tr_eIJ$e "EPSI=$e EPSJ=$e"
  go tr_eJ$e  "EPSJ=$e"
  go tr_eI$e  "EPSI=$e"
done
wait
