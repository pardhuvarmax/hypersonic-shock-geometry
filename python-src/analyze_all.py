"""Summarise every run in runs/ with the erf-fit pipeline.
Reliability flag from the final residual:  OK (<1e-6)   STALL (1e-6..1e-3: converged-ish, check the probe)   UNCONV (>=1e-3 or NaN).
kappa0 of an UNCONV run is printed in [brackets] and left out of the plots: it is not a clean measurement.
usage: python analyze_all.py [--vtk]"""
import glob, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import shockgeom as sg
from measure import measure, curvature_profile, ELLS

def status(res):
    if not np.isfinite(res): return "UNCONV"
    return "OK" if res < 1e-6 else ("STALL" if res < 1e-3 else "UNCONV")

rows = []
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
for d in sorted(glob.glob("runs/*/sol.dat")):
    name = d.split("/")[1]
    try:
        o, pts = measure(d)
    except Exception as e:
        print(f"skip {name}: {e}"); continue
    try: res = float(open(f"runs/{name}/residual.log").read().split()[-1])
    except Exception: res = float("nan")
    o["name"], o["residual"], o["status"] = name, res, status(res); rows.append(o)
    if o["status"] != "UNCONV":
        y, k = curvature_profile(pts, 0.2)
        ax[0].plot(y, k, label=f"{name} [{o['status']}]"); ax[1].plot(pts[:, 1], pts[:, 0], ".", ms=3, label=name)
    if "--vtk" in sys.argv: sg.write_vtk(d, f"runs/{name}/sol.vtk")
yy = np.linspace(0, 3, 200)
ax[1].plot(yy, sg.billig_curve(6, yy), "k-", label="Billig")
ax[0].axhline(1 / sg.billig(6)[1], color="k", ls="--", label="Billig kappa0")
ax[0].set(xlabel="y", ylabel="kappa", xlim=(-2, 2), ylim=(-0.5, 1.5), title="curvature, ell=0.2R (erf); converged runs only")
ax[1].set(xlabel="y", ylabel="x", xlim=(0, 3), ylim=(-1.8, -1.2), title="extracted shock (erf); converged runs only")
ax[0].legend(fontsize=6); ax[1].legend(fontsize=6); fig.tight_layout(); fig.savefig("results/shock_geometry.png", dpi=140)

def fmt(o, key):
    v = o[key]; return f"{v:.3f}" if o["status"] != "UNCONV" else f"[{v:.3f}]"
print(f"{'run':20s} {'resid':>9s} {'status':>7s} {'standoff':>8s} {'err%':>5s} " + " ".join(f"{'k0(l='+format(e,'.1f')+')':>9s}" for e in ELLS) + f" {'k0(CV)':>8s} {'l_CV':>5s} {'scat/h':>6s} {'shapeRMS':>8s}")
for o in rows:
    print(f"{o['name']:20s} {o['residual']:9.1e} {o['status']:>7s} {o['standoff']:8.4f} {100*(o['standoff']/o['billig_standoff']-1):5.1f} "
          + " ".join(f"{fmt(o, f'k0_{e:.2f}'):>9s}" for e in ELLS) + f" {fmt(o, 'k0_cv'):>8s} {o['ell_cv']:5.2f} {o['scatter_h']:6.3f} {o['shape_rms']:8.4f}")
n = {s: sum(o['status'] == s for o in rows) for s in ("OK", "STALL", "UNCONV")}
print(f"Billig: standoff {rows[0]['billig_standoff']:.4f}, kappa0 {rows[0]['billig_k0']:.4f}.  {n['OK']} OK, {n['STALL']} STALL, {n['UNCONV']} UNCONV ([bracketed] kappa0 = not a clean measurement).")
print("k0(CV): cross-validated smoothing length, floored at 0.1 R; l_CV is the chosen length. Fixed-scale columns are scale-space checks.")
