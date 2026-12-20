#!/usr/bin/env python3
"""Figures -> figures/bw/. usage: python -I make_figs.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import shockgeom as sg, shockloc as sl
from measure import measure, curvature_profile
import jitter, wake
os.makedirs("figures/bw", exist_ok=True)
from cycler import cycler
plt.rcParams.update({"font.size":8,"axes.prop_cycle":cycler(color=["k"]*4,linestyle=["-","--",":","-."]),"axes.grid":False,"savefig.bbox":"tight","figure.facecolor":"white"})
def mirror(f):  # half plane -> full plane arrays (x, y, q)
    return {k: np.concatenate([v, v if k != "y" else -v]) if k not in ("v",) else np.concatenate([v, -v]) for k, v in f.items()}
def field(ax, path, key="rho", xl=(-2, 3), yl=(-2.5, 2.5), vmax=None, title=""):
    Nt, Nr, M, f = sg.load(path); m = mirror(f)
    pc = ax.pcolormesh(m["x"], m["y"], m[key], cmap="Greys", vmax=vmax, shading="auto", rasterized=True)
    ax.add_patch(plt.Circle((0, 0), 1, fc="0.85", ec="k")); ax.set(xlim=xl, ylim=yl, aspect=1, title=title); return pc
# 1: converged flow field, density and Mach (96x240 HLLE)
fig, ax = plt.subplots(1, 2, figsize=(12, 5))
p = "runs/long_hlle_va/sol.dat"; Nt, Nr, M, f = sg.load(p); f["mach"] = np.hypot(f["u"], f["v"]) / np.sqrt(1.4 * f["p"] / f["rho"])
for a, k, t in zip(ax, ("rho", "mach"), ("density", "Mach number")):
    m = mirror(f); pc = a.pcolormesh(m["x"], m["y"], m[k], cmap="Greys", shading="auto", rasterized=True)
    a.add_patch(plt.Circle((0, 0), 1, fc="0.85", ec="k")); a.set(xlim=(-2, 3), ylim=(-2.5, 2.5), aspect=1, title=f"{t}, 96x240 HLLE+van Albada"); plt.colorbar(pc, ax=a, shrink=0.8)
fig.tight_layout(); fig.savefig("figures/bw/01_flowfield_96.pdf"); plt.close(fig)
# 2: front-shock density zoom, HLLC vs shear vs sensor vs HLLE (192x480)
runs = [("HLLC (100k)", "tr192_hllc_long"), ("shear diffusion everywhere", "tr192_shIJ_long"), ("sensor t=20", "tr192_sens20"), ("HLLE, not converged", "grid_192")]
fig, ax = plt.subplots(2, 2, figsize=(11, 8))
for a, (lab, c) in zip(ax.ravel(), runs):
    Nt, Nr, M, f = sg.load(f"runs/{c}/sol.dat"); pc = a.pcolormesh(f["x"], f["y"], f["rho"], cmap="Greys", vmin=3.5, vmax=6.2, shading="auto", rasterized=True)
    a.set(xlim=(-1.55, -1.3), ylim=(0, 0.6), title=lab, aspect=1)
fig.colorbar(pc, ax=ax, shrink=0.7, label="density"); fig.suptitle("192x480 post-shock density near the axis (plateau jitter = ray-to-ray streaks)")
fig.savefig("figures/bw/02_shock_zoom_192.pdf"); plt.close(fig)
# 3: ray-to-ray position residual and plateau residual vs y (192x480)
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
for lab, c in runs[:3]:
    Nt, Nr, M, f = sg.load(f"runs/{c}/sol.dat"); up = f["y"][:, 0] >= 0; f = {k: v[up] for k, v in f.items()}
    co = sl._coarse(f, Nr); r = np.hypot(f["x"], f["y"]); Y, pl = [], []
    for i, (j, rs, h, jump, ang) in enumerate(co):
        y = rs * np.sin(ang)
        if y > 1.5: break
        Y.append(y); pl.append(f["rho"][i][j - 6:j + 7][:3].mean())
    Y, pl = np.array(Y), np.array(pl); res = pl - np.polyval(np.polyfit(Y**2, pl, 3), Y**2)
    ax[0].plot(Y, pl, ".-", ms=3, label=lab); ax[1].plot(Y, 100 * res / pl.mean(), ".-", ms=3, label=lab)
ax[0].set(xlabel="y", ylabel="post-shock plateau density", title="plateau density along the shock"); ax[1].set(xlabel="y", ylabel="deviation from smooth cubic (%)", title="ray-to-ray jitter"); ax[0].legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/bw/03_plateau_jitter_192.pdf"); plt.close(fig)
# 4: wake density difference vs HLLC (96x240): shear everywhere vs sensor
fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
A = sg.load("runs/tr_hllc/sol.dat")[3]
for a, (lab, c) in zip(ax, (("shear everywhere", "tr_shIJ"), ("sensor t=2", "tr_sens2"), ("sensor t=20", "tr_sens20"))):
    B = sg.load(f"runs/{c}/sol.dat")[3]; d = np.abs(B["rho"] - A["rho"]) / A["rho"]
    m = mirror({"x": A["x"], "y": A["y"], "d": d}); pc = a.pcolormesh(m["x"], m["y"], m["d"], cmap="Greys", vmin=0, vmax=0.5, shading="auto", rasterized=True)
    a.add_patch(plt.Circle((0, 0), 1, fc="0.85", ec="k")); a.set(xlim=(-2, 3), ylim=(-2.5, 2.5), aspect=1, title=lab)
fig.suptitle("|rho - rho_HLLC| / rho_HLLC at 96x240"); fig.colorbar(pc, ax=ax, shrink=0.8); fig.savefig("figures/bw/04_wake_difference_96.pdf"); plt.close(fig)
# 5: shock position and kappa, mine vs OpenFOAM
fig, ax = plt.subplots(1, 3, figsize=(15, 4))
for a, (g, mine, of) in zip(ax, (("48x120", "grid_48", "of48"), ("96x240", "long_hlle_va", "of96"), ("192x480", "grid_192", "of192"))):
    for lab, p, ls in (("mine", f"runs/{mine}/sol.dat", "-"), ("OpenFOAM", f"openfoam/sol/{of}_t20.dat", "--")):
        o, pts = measure(p); y, k = curvature_profile(pts, 0.4); a.plot(y, -k, ls, label=f"{lab}  k0={o['k0_0.40']:.3f}")
    a.axhline(1 / sg.billig(6)[1], c="k", ls=":", label="Billig"); a.set(xlim=(-2, 2), ylim=(0, 1), xlabel="y", ylabel="kappa (l=0.4 R)", title=g); a.legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/bw/05_openfoam_vs_mine.pdf"); plt.close(fig)
# 6: kappa0 vs smoothing length, all 192 variants + Billig
from compare_loc import kappa0_phys
ells = [0.05, 0.1, 0.2, 0.3, 0.4, 0.6]; plt.figure(figsize=(7, 4.5))
for lab, c in runs[:3]:
    pts = measure(f"runs/{c}/sol.dat")[1]; plt.plot(ells, [kappa0_phys(pts, e)[0] for e in ells], marker="o", ms=3, mfc="none", label=lab)
pts = measure("openfoam/sol/of192_t20.dat")[1]; plt.plot(ells, [kappa0_phys(pts, e)[0] for e in ells], "s--", c="k", label="OpenFOAM 192x480")
plt.axhline(1 / sg.billig(6)[1], c="gray", ls=":", label="Billig"); plt.ylim(0, 0.9); plt.xlabel("smoothing length / R"); plt.ylabel("kappa0"); plt.legend(fontsize=8); plt.title("scale-space kappa0, 192x480")
plt.tight_layout(); plt.savefig("figures/bw/06_kappa0_scale_space_192.pdf")
