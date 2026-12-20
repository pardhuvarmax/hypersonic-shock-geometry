#!/usr/bin/env bash
# HLLC (flux 0) + van Albada (limiter 2); name Nth Nr iters threads RECON
cd "$(dirname "$0")/../runs"
go(){ n=$1; nt=$2; nr=$3; it=$4; th=$5; rc=$6; mkdir -p $n; (cd $n; env RECON=$rc PROBE_I=5 PROBE_J=$((nr*161/480)) OMP_NUM_THREADS=$th ../../bin/euler2d_v2 6 $nt $nr 2 0 $it 0 sol.dat > run.log 2>&1) & }
go hc_char_48 48 120 80000 3 char
go hc_prim_48 48 120 80000 3 prim
go hc_char_96 96 240 80000 8 char
go hc_char_192 192 480 60000 10 char
wait
