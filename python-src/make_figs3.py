#!/usr/bin/env python3
"""kappa(y) along the whole shock vs Billig's analytic kappa(y). MODE=bw|color"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from cycler import cycler
import shockgeom as sg
from measure import measure, curvature_profile
MODE = os.environ.get("MODE", "bw"); out = "figures/bw" if MODE == "bw" else "figures/color"
plt.rcParams.update({"font.size": 8, "savefig.bbox": "tight"})
if MODE == "bw": plt.rcParams["axes.prop_cycle"] = cycler(color=["k"] * 6, linestyle=["-", "--", ":", "-."] + ["-", "--"])
d, Rc = sg.billig(6); b = np.arcsin(1 / 6)
def kb(y):  # analytic curvature of the Billig hyperbola x(y)
    X = lambda y: 1 + d - Rc / np.tan(b) ** 2 * (np.sqrt(1 + (y * np.tan(b) / Rc) ** 2) - 1)
    h = 1e-4; x1 = (X(y + h) - X(y - h)) / (2 * h); x2 = (X(y + h) - 2 * X(y) + X(y - h)) / h ** 2
    return np.abs(x2) / (1 + x1 ** 2) ** 1.5
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8)); yy = np.linspace(0, 2.2, 200); stats = []
for a, ell in zip(ax, (0.4, 0.2)):
    a.plot(yy, kb(yy), lw=2.0, c="k" if MODE == "bw" else "C3", ls="-", label="Billig (analytic)")
    for lab, p in (("96x240 HLLE", "runs/long_hlle_va/sol.dat"), ("OpenFOAM 96x240", "openfoam/sol/of96_t20.dat"), ("OpenFOAM 192x480", "openfoam/sol/of192_t20.dat")):
        o, pts = measure(p); y, k = curvature_profile(pts, ell); m = (y >= 0) & (y <= 2.2); a.plot(y[m], -k[m], label=lab)
        sel = (y >= 0) & (y <= 1.5); stats.append((ell, lab, float(np.sqrt(np.mean((-k[sel] - kb(y[sel])) ** 2))), float(np.max(np.abs(-k[sel] - kb(y[sel]))))))
    a.set(xlabel="y/R", ylabel="shock curvature kappa R", title=f"smoothing length {ell} R", ylim=(0, 0.6)); a.legend(fontsize=6.5)
fig.tight_layout(); fig.savefig(f"{out}/10_kappa_profile_billig.pdf")
for s in stats: print("ell %.1f %-18s rms %.3f max %.3f (0<y<1.5)" % s)
