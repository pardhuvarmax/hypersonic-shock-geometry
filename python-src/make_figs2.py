#!/usr/bin/env python3
"""Extra figures: residual histories, jitter summary, Monte Carlo curvature histogram. usage: MODE=bw|color python -I make_figs2.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from cycler import cycler
import shockgeom as sg, jitter
from measure import measure
from compare_loc import kappa0_phys
MODE = os.environ.get("MODE", "bw"); out = "figures/bw" if MODE == "bw" else "figures/color"; os.makedirs(out, exist_ok=True)
plt.rcParams.update({"font.size": 8, "savefig.bbox": "tight", "axes.grid": False})
if MODE == "bw": plt.rcParams["axes.prop_cycle"] = cycler(color=["k"] * 7, linestyle=["-", "--", ":", "-.", (0, (5, 1)), (0, (1, 1)), (0, (3, 1, 1, 1))])
ref = lambda n: np.loadtxt(f"runs/{n}/residual.log")
# fig 07 residual histories
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
for n, lab in (("grid_48", "48x120 HLLE"), ("long_hlle_va", "96x240 HLLE"), ("grid_192", "192x480 HLLE")):
    d = ref(n); ax[0].semilogy(d[:, 0] / 1e3, d[:, 1], label=lab)
for n, lab in (("hc_char_96", "96x240 HLLC"), ("hc_char_192", "192x480 HLLC (60k)"), ("tr192_hllc_long", "192x480 HLLC (100k)"), ("tr192_shIJ_long", "192x480 shear diff."), ("tr192_sens20", "192x480 sensor t=20")):
    d = ref(n); ax[1].semilogy(d[:, 0] / 1e3, d[:, 1], label=lab)
for a, t in zip(ax, ("(a) HLLE + van Albada", "(b) HLLC and variants")): a.set(xlabel="iterations / 1000", ylabel="density residual", title=t, ylim=(1e-11, 20)); a.legend(fontsize=6.5)
fig.tight_layout(); fig.savefig(f"{out}/07_residual_histories.pdf"); plt.close(fig)
# fig 08 jitter summary
runs = [("tr_hllc", "HLLC"), ("tr_hlle", "HLLE"), ("tr_shJ", "shear radial"), ("tr_shIJ", "shear both"), ("tr_sens20", "sensor t=20")]
runs192 = [("tr192_hllc_long", "HLLC"), ("tr192_shJ", "shear radial"), ("tr192_shIJ_long", "shear both"), ("tr192_sens", "sensor t=0.5"), ("tr192_sens20", "sensor t=20")]
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.6))
for a, rr, t in zip(ax, (runs, runs192), ("(a) 96x240", "(b) 192x480")):
    v = [jitter.jitter(f"runs/{n}/sol.dat", ymax=0.9)["pos_h"] for n, _ in rr]
    a.bar(range(len(v)), v, color=("0.35" if MODE == "bw" else None), edgecolor="k", linewidth=0.6, hatch=None)
    a.set_xticks(range(len(v))); a.set_xticklabels([l for _, l in rr], rotation=25, ha="right"); a.set(ylabel="near-axis position jitter (h)", title=t)
    for i, x in enumerate(v): a.text(i, x + 0.002, f"{x:.3f}", ha="center", fontsize=6.5)
fig.tight_layout(); fig.savefig(f"{out}/08_jitter_summary.pdf"); plt.close(fig)
# fig 09 Monte Carlo
rng = np.random.default_rng(7); b = np.arcsin(1 / 6); Rc = 1 / 0.433; D = 0.447
pts0 = measure("runs/hc_char_192/sol.dat")[1]; ys = pts0[:, 1]; h = 0.00383
xs_true = -(1 + D - Rc / np.tan(b) ** 2 * (np.sqrt(1 + (ys * np.tan(b) / Rc) ** 2) - 1))
print("noise-free kappa0 check:", [round(float(kappa0_phys(np.c_[xs_true, ys], e)[0]), 3) for e in (0.1, 0.2, 0.4)])
res = {}
for sig in (0.12, 0.05):
    res[sig] = np.array([[kappa0_phys(np.c_[xs_true + rng.normal(0, sig * h, len(ys)), ys], e)[0] for e in (0.1, 0.2, 0.4)] for _ in range(1500)])
    r = res[sig]; print(f"sigma {sig}h:", ["%.3f +- %.3f (5-95%%: %.2f..%.2f)" % (r[:, k].mean(), r[:, k].std(), *np.percentile(r[:, k], [5, 95])) for k in range(3)], "P(k0(0.1)<=0.19)=%.3f" % np.mean(r[:, 0] <= 0.19))
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.4), sharey=True)
for k, (a, e) in enumerate(zip(ax, (0.1, 0.2, 0.4))):
    a.hist(res[0.12][:, k], bins=np.linspace(0, 1.1, 45), histtype="step", color="k" if MODE == "bw" else "C0", label="0.12 h (HLLC level)")
    a.hist(res[0.05][:, k], bins=np.linspace(0, 1.1, 45), histtype="step", color="k" if MODE == "bw" else "C1", ls="--", label="0.05 h (HLLE level)")
    a.axvline(0.433, c="gray", lw=0.8, ls=":"); a.set(xlabel=f"kappa0, l = {e} R", title=f"({'abc'[k]})")
ax[0].set_ylabel("draws"); ax[0].legend(fontsize=6); fig.tight_layout(); fig.savefig(f"{out}/09_montecarlo.pdf"); plt.close(fig)
