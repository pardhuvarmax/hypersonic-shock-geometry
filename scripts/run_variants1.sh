#!/usr/bin/env bash
# 192x480, HLLE+van Albada, delta 0, CFL 0.4; each variant 50000 its with probe on cell (5,161)
cd "$(dirname "$0")/../runs"
go(){ n=$1; th=$2; shift 2; mkdir -p $n; (cd $n; env PROBE_I=5 PROBE_J=161 OMP_NUM_THREADS=$th "$@" ../../bin/euler2d_v2 6 192 480 2 1 50000 0 sol.dat > run.log 2>&1) & }
go v_char 5 RECON=char
go v_startup8000 5 STARTUP=8000
go v_hyb3 5 HYB=3.0
go v_symfo8 5 SYMFO=8
go v_cons 4 RECON=cons
wait
