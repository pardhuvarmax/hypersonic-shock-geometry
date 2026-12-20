#!/usr/bin/env bash
# Start-up transient in slow motion: 192x480 HLLE + van Albada, time accurate, first order until t = 0.5, then second order; a snapshot every 0.005 up to t = 2.
cd "$(dirname "$0")/../runs"; mkdir -p startup_192; cd startup_192
env GLOBALDT=1 SNAP=0.005 TMAX=2.0 STARTUP=1 STARTT=0.5 OMP_NUM_THREADS=4 ../../bin/euler2d_v6 6 192 480 2 1 2000000 0 sol.dat > run.log 2>&1
