#!/usr/bin/env bash
# Time-accurate FULL-plane 192x480 (Nt = 384), HLLE + van Albada, primitive reconstruction, seeded asymmetric perturbation PERT, first order until t = 0.6, to t = 12.
cd "$(dirname "$0")/../runs"
mkdir -p fw_192; cd fw_192
env FULL=1 PERT=1e-3 GLOBALDT=1 SNAP=0.06 TMAX=12 STARTUP=1 STARTT=0.6 OMP_NUM_THREADS=12 ../../bin/euler2d_v6 6 384 480 2 1 5000000 0 sol.dat > run.log 2>&1
