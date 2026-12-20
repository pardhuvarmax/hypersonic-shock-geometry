#!/usr/bin/env bash
# Time-accurate runs (global dt) that write snapshots for the video: HLLE + van Albada, primitive reconstruction.
cd "$(dirname "$0")/../runs"
go(){ n=$1; N=$2; M=$3; tmax=$4; snap=$5; su=$6; th=$7; mkdir -p $n; (cd $n; env GLOBALDT=1 SNAP=$snap TMAX=$tmax STARTUP=$su OMP_NUM_THREADS=$th ../../bin/euler2d_v5 6 $N $M 2 1 2000000 0 sol.dat > run.log 2>&1) & }
go video_96  96  240 6.0 0.03  600  10
go video_192 192 480 5.0 0.025 1200 12
wait
