#!/usr/bin/env bash
cd "$(dirname "$0")/../runs"
go(){ n=$1; th=$2; nt=$3; shift 3; mkdir -p $n; (cd $n; env PROBE_I=5 PROBE_J=161 OMP_NUM_THREADS=$th "$@" ../../bin/euler2d_v2 6 $nt 480 2 1 50000 0 sol.dat > run.log 2>&1) & }
go v_full 12 384 FULL=1 PERT=1e-3     # full plane, no symmetry boundary, small asymmetric seed
go v_symfo2 6 192 SYMFO=2
go v_symfo4 6 192 SYMFO=4
wait
