#!/usr/bin/env python3
"""Explainer video of the measurement pipeline on a converged solution (default runs/long_hlle_va, 96x240):
 part 1  ray by ray: the density is sampled along the pressure-gradient normal, an erf is fitted, and the shock point is the erf centre;
 part 2  the located points are joined by a smoothing spline; the smoothing length l is swept and the curvature profile and kappa0 follow.
usage: python -I python-src/make_video_pipeline.py [run] [fps] [workers] -> videos/pipeline_<run>.mp4"""
import sys, os, shutil, subprocess, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from multiprocessing import Pool
from scipy.optimize import least_squares
from scipy.special import erf
import shockgeom as sg, shockloc as sl
from compare_loc import kappa0_phys
from measure import curvature_profile
run = sys.argv[1] if len(sys.argv) > 1 else "long_hlle_va"; fps = int(sys.argv[2]) if len(sys.argv) > 2 else 20; nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 12
Nt, Nr, M, f = sg.load(f"runs/{run}/sol.dat"); BD, BRC = sg.billig(M); KB = 1 / BRC
def trace(m=6):
    """Re-implements shockloc.localise_all (erf) but keeps every ray's samples and fit; verified against it below."""
    rho_i, p_i = sl._interps(f); co = sl._coarse(f, Nr); rmax = np.hypot(f["x"], f["y"]).max(); T = []
    for i, (j, rs, h, jump, ang) in enumerate(co):
        if rs > 0.8 * rmax or jump < 1.5 or ang > np.radians(100.0): continue
        c = np.array([-rs * np.cos(ang), rs * np.sin(ang)]); d = 1.5 * h
        gx = (p_i(c[0] + d, c[1]) - p_i(c[0] - d, c[1])) / (2 * d); gy = (p_i(c[0], c[1] + d) - p_i(c[0], c[1] - d)) / (2 * d)
        n = -np.array([gx, gy], dtype=float)
        if not np.all(np.isfinite(n)) or np.hypot(*n) == 0: continue
        n /= np.hypot(*n); n = -n if n[0] > 0 else n
        xi = np.linspace(-m * h, m * h, 2 * m + 1); q = c[None, :] + xi[:, None] * n[None, :]; rho = rho_i(q[:, 0], q[:, 1])
        if not np.all(np.isfinite(rho)): continue
        r_dn, r_up = rho[:3].mean(), rho[-3:].mean()
        res = lambda a: 0.5 * (a[0] + a[1]) + 0.5 * (a[1] - a[0]) * erf((xi - a[2]) / a[3]) - rho
        sol = least_squares(res, [r_dn, r_up, 0.0, 0.5 * h], bounds=([0, 0, -m * h, 0.02 * h], [np.inf, np.inf, m * h, 4 * h]))
        T.append(dict(c=c, n=n, xi=xi, rho=rho, a=sol.x, h=h, pt=c + sol.x[2] * n))
    return T
TR = trace(); PTS = np.array([t["pt"] for t in TR]); ref = sl.localise_all(f, Nr, method="erf")
assert np.allclose(PTS, ref), "trace differs from shockloc.localise_all"
STEP = max(1, len(TR) // 70); IDX = list(range(0, len(TR), STEP)); NB = len(IDX); HOLD = 12
ELLS = np.r_[np.linspace(0.6, 0.08, 90), np.full(20, 0.08)]
KS = [kappa0_phys(PTS, e)[0] for e in ELLS]
def frame(args):
    k, tmpd = args; plt.style.use("dark_background"); fig = plt.figure(figsize=(19.2, 10.8), dpi=100)
    gs = GridSpec(2, 2, figure=fig, width_ratios=[1.25, 1], hspace=0.28, wspace=0.16, left=0.05, right=0.985, top=0.9, bottom=0.08)
    axL = fig.add_subplot(gs[:, 0]); r = np.hypot(f["x"], f["y"]); XM, YM, RM = np.vstack([f["x"][::-1], f["x"]]), np.vstack([-f["y"][::-1], f["y"]]), np.vstack([f["rho"][::-1], f["rho"]])
    axL.pcolormesh(XM, YM, RM, cmap="viridis", vmin=0.5, vmax=6, shading="auto", rasterized=True)
    th = np.linspace(0, 2 * np.pi, 200); axL.fill(np.cos(th), np.sin(th), color="0.8")
    part1 = k < NB + HOLD
    if part1:
        n_ = IDX[min(k, NB - 1)] if k < NB else IDX[-1]; show = [i for i in IDX if i <= n_]; P = PTS[show]
        axL.plot(P[:, 0], P[:, 1], ".", c="w", ms=4); axL.plot(P[:, 0], -P[:, 1], ".", c="w", ms=2, alpha=0.4)
        t = TR[n_]; seg = np.array([t["c"] + t["xi"][0] * t["n"], t["c"] + t["xi"][-1] * t["n"]]); axL.plot(seg[:, 0], seg[:, 1], c="yellow", lw=2); axL.plot(*t["pt"], "o", c="red", ms=7)
        axL.set(xlim=(-2.1, 1.0), ylim=(-2.4, 2.4), aspect=1, title=f"part 1: locate the shock on each ray   (ray {show.index(n_) + 1} of {len(show)} drawn, {len(TR)} total)")
        axA = fig.add_subplot(gs[0, 1]); xs = np.linspace(t["xi"][0], t["xi"][-1], 300) / t["h"]; a = t["a"]
        axA.plot(xs, 0.5 * (a[0] + a[1]) + 0.5 * (a[1] - a[0]) * erf((xs * t["h"] - a[2]) / a[3]), c="tab:orange", lw=2, label="erf fit  \u03c1 = \u00bd(\u03c1\u2081+\u03c1\u2082) + \u00bd(\u03c1\u2082\u2212\u03c1\u2081) erf((\u03be\u2212\u03be*)/w)")
        axA.plot(t["xi"] / t["h"], t["rho"], "o", c="cyan", ms=7, label="density sampled on the normal (13 points)"); axA.axvline(a[2] / t["h"], c="red", lw=1.5, label=f"\u03be* = {a[2] / t['h']:+.2f} h  (shock point),  w = {a[3] / t['h']:.2f} h")
        axA.set(xlabel="distance along the normal, \u03be / h  (positive = upstream)", ylabel="\u03c1 / \u03c1\u221e", title="the erf fit on this ray (yellow line on the left)", ylim=(0, 6.5)); axA.legend(fontsize=9, frameon=False, loc="upper right")
        axB = fig.add_subplot(gs[1, 1]); yy = np.linspace(0, 2.4, 200)
        axB.plot(-sg.billig_curve(M, yy), yy, c="tab:orange", lw=1.4, label="Billig's hyperbola"); axB.plot(-P[:, 0], P[:, 1], ".", c="w", ms=6, label="located shock points")
        axB.set(xlabel="\u2212x / R", ylabel="y / R", title="the points so far (sub-cell accurate)", xlim=(1.0, 3.0), ylim=(0, 2.4)); axB.invert_xaxis() if False else None; axB.legend(fontsize=9, frameon=False, loc="lower right")
    else:
        kk = k - NB - HOLD; kk = min(kk, len(ELLS) - 1); e = ELLS[kk]; _, so, (sx, sy, s) = kappa0_phys(PTS, e); ss = np.linspace(s[0], s[-1], 800)
        axL.plot(PTS[:, 0], PTS[:, 1], ".", c="w", ms=4); axL.plot(PTS[:, 0], -PTS[:, 1], ".", c="w", ms=2, alpha=0.4); axL.plot(sx(ss), sy(ss), c="tab:orange", lw=2)
        axL.set(xlim=(-2.1, 1.0), ylim=(-2.4, 2.4), aspect=1, title=f"part 2: smoothing spline through the points,  \u2113 = {e:.2f} R")
        axA = fig.add_subplot(gs[0, 1]); y, kp = curvature_profile(PTS, e); m = y >= 0
        axA.plot(y[m], -kp[m], c="tab:orange", lw=2, label=f"measured \u03ba(y),  \u2113 = {e:.2f} R"); yy = np.linspace(0, 2.2, 200); R_, b_ = BRC, np.arcsin(1 / M)
        kb = (1 / (R_ * np.tan(b_) ** 2)) if False else None
        axA.axhline(KB, c="w", ls=":", lw=1, label=f"Billig \u03ba\u2080 = {KB:.3f}"); axA.set(xlim=(0, 2.2), ylim=(0, 0.9), xlabel="y / R", ylabel="shock curvature \u03ba R", title="curvature along the shock"); axA.legend(fontsize=10, frameon=False, loc="upper right")
        axB = fig.add_subplot(gs[1, 1]); axB.plot(ELLS[:kk + 1], KS[:kk + 1], c="tomato", lw=2.5); axB.plot(ELLS, KS, c="tomato", lw=0.6, alpha=0.25); axB.plot(e, KS[kk], "o", c="w")
        axB.axhline(KB, c="w", ls=":", lw=1); axB.set(xlim=(0.6, 0.05), ylim=(0.2, 0.8), xlabel="smoothing length \u2113 / R   (decreasing \u2192)", ylabel="\u03ba\u2080 R at the stagnation point", title="stagnation curvature against smoothing length")
        axB.text(0.55, 0.77, "long \u2113: flat, about 0.433 (a little above Billig)\nshort \u2113: begins to follow the noise", fontsize=10, color="0.8", va="top")
    fig.suptitle(f"How the shock curvature is measured   |   Mach {M:g}, {Nt}\u00d7{Nr} cells, Billig stand-off {BD:.4f}, \u03ba\u2080 = {KB:.3f}", fontsize=15, y=0.965)
    fig.savefig(f"{tmpd}/f{k:05d}.png"); plt.close(fig); return k
if __name__ == "__main__":
    NF = NB + HOLD + len(ELLS); tmpd = tempfile.mkdtemp(prefix="pvid_", dir=os.environ.get("TMPDIR", "/tmp")); sel = [int(x) for x in os.environ["FRAMES"].split(",")] if os.environ.get("FRAMES") else range(NF)
    with Pool(nproc) as p: p.map(frame, [(k, tmpd) for k in sel])
    if os.environ.get("FRAMES"): print("test frames in", tmpd, "of", NF); sys.exit(0)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(fps), "-i", f"{tmpd}/f%05d.png", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", f"videos/pipeline_{run}.mp4"], check=True)
    shutil.rmtree(tmpd); print("wrote", f"videos/pipeline_{run}.mp4", NF, "frames")
