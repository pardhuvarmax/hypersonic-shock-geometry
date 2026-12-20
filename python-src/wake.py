#!/usr/bin/env python3
"""Wake/shear-layer damage check: compare run B against reference run A on the same grid.
Reports rms relative density difference in the front (x<0) and wake (x>0, r<3) regions, and the peak |vorticity|
and peak density gradient magnitude in the wake. usage: wake.py ref run [run ...]"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import shockgeom as sg
def stats(path):
    Nt, Nr, M, f = sg.load(path); return f
def vort_grad(f):
    # per-ray finite differences along the grid index (cell-centred, structured): gradient magnitude of rho and |curl| via index metrics
    x, y, u, v, r = f["x"], f["y"], f["u"], f["v"], f["rho"]
    def d(a, ax): return np.gradient(a, axis=ax)
    xi, yi = d(x, 0), d(y, 0); xj, yj = d(x, 1), d(y, 1); J = xi * yj - xj * yi
    def gx(a): return (d(a, 0) * yj - d(a, 1) * yi) / J
    def gy(a): return (-d(a, 0) * xj + d(a, 1) * xi) / J
    return np.abs(gx(v) - gy(u)), np.hypot(gx(r), gy(r))
def report(ref, run):
    fa, fb = stats(f"runs/{ref}/sol.dat"), stats(f"runs/{run}/sol.dat")
    rad = np.hypot(fa["x"], fa["y"]); out = {}
    for name, m in (("front", fa["x"] < 0), ("wake", (fa["x"] > 0) & (rad < 3))):
        out[name] = np.sqrt(np.mean(((fb["rho"] - fa["rho"]) / fa["rho"])[m] ** 2)) * 100
    wm = (fa["x"] > 0) & (rad < 3)
    for tag, f in (("A", fa), ("B", fb)):
        w, g = vort_grad(f); out["vort" + tag] = w[wm].max(); out["grad" + tag] = g[wm].max()
        out["wakeP" + tag] = f["p"][wm].mean()
    return out
if __name__ == "__main__":
    ref = sys.argv[1]
    for r in sys.argv[2:]:
        o = report(ref, r)
        print(f"{r:20s} drho_rms front {o['front']:.2f}%  wake {o['wake']:.2f}% | wake peak vorticity {o['vortB']:.1f} (ref {o['vortA']:.1f})  peak |grad rho| {o['gradB']:.1f} (ref {o['gradA']:.1f})  mean p {o['wakePB']:.4f} (ref {o['wakePA']:.4f})")
