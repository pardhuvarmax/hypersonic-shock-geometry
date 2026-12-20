#!/usr/bin/env bash
# shock-sensor-gated shear diffusion (SHKTHR) + longer shear-diffused 192x480; van Albada, char recon
cd "$(dirname "$0")/../runs"
go(){ n=$1; N=$2; M=$3; its=$4; th=$5; envs=$6; mkdir -p $n; (cd $n; env RECON=char $envs OMP_NUM_THREADS=$th ../../bin/euler2d_v4 6 $N $M 2 0 $its 0 sol.dat > run.log 2>&1) & }
go tr_sens   96 240 30000 2 "SHEARI=1 SHEARJ=1 SHKTHR=0.5"
go tr_sens2  96 240 30000 2 "SHEARI=1 SHEARJ=1 SHKTHR=2"
go tr192_sens 192 480 100000 5 "SHEARI=1 SHEARJ=1 SHKTHR=0.5"
go tr192_shIJ_long 192 480 100000 5 "SHEARI=1 SHEARJ=1"
go tr192_hllc_long 192 480 100000 5 ""
wait
