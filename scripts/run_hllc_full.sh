#!/usr/bin/env bash
# HLLC + characteristic reconstruction + van Albada on the FULL plane (no symmetry boundary)
# name Nt_full Nr iters threads PERT   (Nt_full = 2x the half-plane count, same angular spacing)
cd "$(dirname "$0")/../runs"
go(){ n=$1; nt=$2; nr=$3; it=$4; th=$5; pe=$6; mkdir -p $n; (cd $n; env RECON=char FULL=1 PERT=$pe OMP_NUM_THREADS=$th ../../bin/euler2d_v2 6 $nt $nr 2 0 $it 0 sol.dat > run.log 2>&1) & }
go hcf_96_seed 192 240 80000 6 1e-3
go hcf_96_noseed 192 240 80000 4 0
go hcf_192_seed 384 480 60000 14 1e-3
wait
