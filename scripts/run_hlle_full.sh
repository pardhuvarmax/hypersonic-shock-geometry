#!/usr/bin/env bash
# HLLE (flux 1) + van Albada (2) + primitive reconstruction, FULL plane, 192x480 (Nt_full = 384). name PERT threads
cd "$(dirname "$0")/../runs"
go(){ n=$1; pe=$2; th=$3; mkdir -p $n; (cd $n; env FULL=1 PERT=$pe PROBE_I=5 PROBE_J=161 OMP_NUM_THREADS=$th ../../bin/euler2d_v2 6 384 480 2 1 60000 0 sol.dat > run.log 2>&1) & }
go hef_192_seed 1e-3 12
go hef_192_noseed 0 12
wait
