#!/usr/bin/env python3
"""Shock-fitted reference for the Mach sweep: two resolutions and two domain sizes per Mach number, and the smoothing-spline
estimator of the captured runs applied to the fitted (smooth) shock, which measures its bias at ell = 0.1/0.2/0.4 R.
Writes results/shockfit_sweep.csv and results/shockfit_shapes.npz.   usage: shockfit_sweep.py [M ...]"""
import csv, pathlib, sys; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import shockfit as sf, shockgeom as sg
from compare_loc import kappa0_phys
R = pathlib.Path(__file__).resolve().parent.parent / "results"
Ms = [float(m) for m in sys.argv[1:]] or [3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 18, 20, 30, 50, 100]
rows, shapes = [], {}
for M in Ms:
    for Nz, Nth, tm in ((12, 24, 60), (16, 32, 60), (14, 28, 68)):
        try: o, (th, h, z, Q) = sf.solve(M, Nz, Nth, tm)
        except FloatingPointError as e: print(e, flush=True); continue
        c = np.polynomial.chebyshev.Chebyshev.fit(th, 1 + h, Nth, domain=[-np.radians(tm), np.radians(tm)])
        t = (np.arange(96) + .5) * np.pi / 96; t = t[t < np.radians(tm)]; pts = np.c_[-c(t) * np.cos(t), c(t) * np.sin(t)]
        for e in (.1, .2, .4): o[f"k0_est_{e}"] = kappa0_phys(pts, e)[0]
        tt = np.linspace(0, np.radians(tm), 400); y = c(tt) * np.sin(tt); k = y < 1.5
        o["billig_shape_rms"] = float(np.sqrt(np.mean((-c(tt[k]) * np.cos(tt[k]) - sg.billig_curve(M, y[k])) ** 2)))
        rows.append(o); shapes[f"M{M:g}_{Nz}x{Nth}_t{tm}"] = np.c_[tt, c(tt)]
        print(f"M{M:g} {Nz}x{Nth} {tm}: {o['it']} res {o['res']:.0e} d {o['standoff']:.6f} k0 {o['kappa0']:.6f} est {o['k0_est_0.1']:.4f} {o['k0_est_0.2']:.4f} {o['k0_est_0.4']:.4f} "
              f"p0 {o['p0']:.0e} H {o['Herr']:.0e} S {o['dSwall']:.0e} Mout {o['mout']:.2f} | Billig {o['bill_d']:.4f} {o['bill_k']:.4f}", flush=True)
        with open(R / "shockfit_sweep.csv", "w", newline="") as f:
            w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)
        np.savez(R / "shockfit_shapes.npz", **shapes)
