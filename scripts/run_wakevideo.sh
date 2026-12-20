#!/usr/bin/env bash
# Time-accurate 96x240 HLLC (flux 0) + van Albada + characteristic reconstruction, with and without shear-wave diffusion; snapshots for the wake-damage video. First order until physical time STARTT=1.5 (an iteration-count start-up of 600 blew up, see README).
cd "$(dirname "$0")/../runs"
go(){ n=$1; envs=$2; mkdir -p $n; (cd $n; env RECON=char GLOBALDT=1 SNAP=0.025 TMAX=5.0 STARTUP=1 STARTT=1.5 $envs OMP_NUM_THREADS=5 ../../bin/euler2d_v6 6 96 240 2 0 2000000 0 sol.dat > run.log 2>&1) & }
go wv_hllc  ""
go wv_shear "SHEARI=1 SHEARJ=1"
go wv_s2    "SHEARI=1 SHEARJ=1 SHKTHR=2"
go wv_s20   "SHEARI=1 SHEARJ=1 SHKTHR=20"
wait
