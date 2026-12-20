#!/usr/bin/env bash
# OpenFOAM-14 shockFluid (Kurganov) cylinder cross-check, minmod, t=20.   args: tag Nt_half Nr NPROC
cd "$(dirname "$0")"
tag=$1; nt=$2; nr=$3; np=$4
source /opt/OpenFOAM/OpenFOAM-14/etc/bashrc
T_UPWIND=0.25 NPROC=$np python3 make_case.py cases/$tag 6 $nt $nr 20 0.2 Minmod > /dev/null
NPROC=$np INIT_FROM=${5:-} ./cases/$tag/Allrun.sh > cases/$tag/allrun.log 2>&1
