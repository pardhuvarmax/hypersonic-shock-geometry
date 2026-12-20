#!/usr/bin/env python3
"""Mach-sweep video (proposal T6 range): steady 96x240 solutions at M = 4..20 (scripts/run_machsweep.sh), one after another.
Each state is a separate steady-state run, NOT a transient. Panels: density with the measured shock points and Billig's hyperbola, Mach number,
and live graphs of stand-off, stagnation curvature (l = 0.4 R, erf pipeline) and wall pressure against Billig / Rayleigh pitot as a function of M.
Runs whose residual did not reach 1e-3 are marked as unconverged.  usage: python -I python-src/make_video_machsweep.py [fps] [workers] -> videos/mach_sweep.mp4"""
import sys, os, shutil, subprocess, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from multiprocessing import Pool
import shockgeom as sg
from compare_loc import kappa0_phys
from measure import measure
fps = int(sys.argv[1]) if len(sys.argv) > 1 else 20; nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 12
G = 1.4; HOLD = 30
MS = [int(x) for x in os.environ["MS"].split(",")] if os.environ.get("MS") else [4, 5, 6, 7, 8, 10, 12, 14, 16, 18, 20]
pitot = lambda M: ((G + 1) ** 2 * M ** 2 / (4 * G * M ** 2 - 2 * (G - 1))) ** (G / (G - 1)) * (1 - G + 2 * G * M ** 2) / (G + 1)
def last_res(M):
    try: return float(open(f"runs/ms_M{M}/residual.log").read().split()[-1])
    except Exception: return np.nan
def one(M):
    o, pts = measure(f"runs/ms_M{M}/sol.dat"); Nt, Nr, _, f = sg.load(f"runs/ms_M{M}/sol.dat")
    yb = pts[:, 1]; kb = kappa0_phys(np.c_[sg.billig_curve(M, yb), yb], 0.4)[0]   # the same estimator on Billig's exact curve at the same y values
    return dict(M=M, kb=kb, so=o["standoff"], k=o["k0_0.40"], pw=f["p"][0, 0], pts=pts, res=last_res(M), rms=o["shape_rms"])
def frame(args):
    k, D, tmpd = args; j = min(k // HOLD, len(MS) - 1); d = D[j]; M = d["M"]; Nt, Nr, _, f = sg.load(f"runs/ms_M{M}/sol.dat")
    plt.style.use("dark_background"); fig = plt.figure(figsize=(19.2, 10.8), dpi=100)
    gs = GridSpec(3, 3, figure=fig, width_ratios=[1.35, 1, 1], hspace=0.5, wspace=0.26, left=0.04, right=0.985, top=0.9, bottom=0.07)
    XM, YM = np.vstack([f["x"][::-1], f["x"]]), np.vstack([-f["y"][::-1], f["y"]]); mir = lambda a: np.vstack([a[::-1], a])
    th = np.linspace(0, 2 * np.pi, 200); lim = (-2.6, 2.6)
    a0 = fig.add_subplot(gs[0:2, 0]); pc = a0.pcolormesh(XM, YM, mir(f["rho"]), cmap="viridis", vmin=0.5, vmax=7, shading="auto", rasterized=True); a0.fill(np.cos(th), np.sin(th), color="0.8")
    P = d["pts"]; a0.plot(P[:, 0], P[:, 1], ".", c="w", ms=3); a0.plot(P[:, 0], -P[:, 1], ".", c="w", ms=3)
    yy = np.linspace(-2.4, 2.4, 300); a0.plot(sg.billig_curve(M, yy), yy, c="tab:orange", lw=1.2, ls="--"); a0.set(xlim=(-3.0, 2.2), ylim=lim, aspect=1, title="density  (white dots: measured shock; orange dashed: Billig's hyperbola)"); plt.colorbar(pc, ax=a0, shrink=0.7, pad=0.01)
    a1 = fig.add_subplot(gs[0:2, 1]); a = np.sqrt(G * f["p"] / f["rho"]); mach = np.hypot(f["u"], f["v"]) / a
    pc = a1.pcolormesh(XM, YM, mir(mach), cmap="turbo", vmin=0, vmax=M, shading="auto", rasterized=True); a1.fill(np.cos(th), np.sin(th), color="0.8"); a1.set(xlim=(-3.0, 3.0), ylim=lim, aspect=1, title="Mach number  (scale 0 to M)"); plt.colorbar(pc, ax=a1, shrink=0.7, pad=0.01)
    a2 = fig.add_subplot(gs[0:2, 2]); a2.axis("off")
    conv = d["res"] < 1e-3; st = "converged" if conv else "NOT converged (limit cycle / unsteady)"
    a2.text(0, 0.98, f"M = {M}", fontsize=44, weight="bold", va="top"); a2.text(0, 0.80, f"steady-state run, residual {d['res']:.1e}\n{st}", fontsize=13, va="top", color="lightgreen" if conv else "salmon", linespacing=1.5)
    bd, brc = sg.billig(M)
    a2.text(0, 0.62, f"stand-off  {d['so']:.3f}   (Billig {bd:.3f}, {100 * (d['so'] / bd - 1):+.1f} %)\n\nk0 R (l = 0.4 R)  {d['k']:.3f}   (Billig {1 / brc:.3f}, {100 * (d['k'] * brc - 1):+.1f} %)\n  same estimator on Billig's exact curve: {d['kb']:.3f}\n\nwall pressure  {d['pw']:.1f}   (pitot {pitot(M):.1f}, {100 * (d['pw'] / pitot(M) - 1):+.1f} %)\n\nrms shape error vs Billig  {d['rms']:.4f} R", fontsize=11, va="top", family="monospace", linespacing=1.35)
    Mx = np.linspace(3.5, 20.5, 200); idx = range(j + 1)
    def live(ax, ydata, ref, lab, title, yl=None, est=None):
        ax.plot(Mx, ref(Mx), c="tab:orange", lw=1.4, label="Billig / exact")
        if est: ax.plot([q["M"] for q in D], [est(q) for q in D], "x--", c="0.75", lw=0.8, ms=6, label="estimator applied to Billig's exact curve"); ax.legend(fontsize=8, frameon=False, loc="lower right")
        for i in range(len(D)): ax.plot(D[i]["M"], ydata(D[i]), "o", mfc="none", mec="0.4", ms=7)
        for i in idx: ax.plot(D[i]["M"], ydata(D[i]), "o", c="lime" if D[i]["res"] < 1e-3 else "tomato", ms=9, mfc="lime" if D[i]["res"] < 1e-3 else "none", mew=2)
        ax.plot(M, ydata(d), "o", mfc="none", mec="w", ms=16); ax.set(xlabel="Mach number", ylabel=lab, title=title, xlim=(3.5, 20.5))
        if yl: ax.set_ylim(*yl)
    live(fig.add_subplot(gs[2, 0]), lambda q: q["so"], lambda m: 0.386 * np.exp(4.67 / m ** 2), "\u0394 / R", "shock stand-off", (0.3, 0.55))
    live(fig.add_subplot(gs[2, 1]), lambda q: q["k"], lambda m: 1 / (1.386 * np.exp(1.8 / (m - 1) ** 0.75)), "\u03ba\u2080 R", "stagnation curvature, \u2113 = 0.4 R", (0.3, 0.8), est=lambda q: q["kb"])
    ax = fig.add_subplot(gs[2, 2]); live(ax, lambda q: q["pw"] / pitot(q["M"]), lambda m: np.ones_like(m), "p_wall / p_pitot", "wall pressure against Rayleigh pitot", (0.9, 1.1))
    fig.suptitle("Mach sweep, inviscid cylinder, 96\u00d7240 cells, HLLE + van Albada   |   each state is a separate steady run   |   filled green = converged, red ring = not converged", fontsize=14, y=0.965)
    fig.savefig(f"{tmpd}/f{k:05d}.png"); plt.close(fig); return k
if __name__ == "__main__":
    with Pool(nproc) as p: D = p.map(one, MS)
    for d in D: print(f"M={d['M']:2d} res {d['res']:.1e} standoff {d['so']:.4f} (Billig {sg.billig(d['M'])[0]:.4f}) k0(0.4) {d['k']:.3f} (estimator on exact Billig {d['kb']:.3f}, Billig {1 / sg.billig(d['M'])[1]:.3f}) p_wall/pitot {d['pw'] / pitot(d['M']):.4f}", flush=True)
    tmpd = tempfile.mkdtemp(prefix="mvid_", dir=os.environ.get("TMPDIR", "/tmp")); NF = HOLD * len(MS); sel = [int(x) for x in os.environ["FRAMES"].split(",")] if os.environ.get("FRAMES") else range(NF)
    with Pool(nproc) as p: p.map(frame, [(k, D, tmpd) for k in sel])
    if os.environ.get("FRAMES"): print("test frames in", tmpd); sys.exit(0)
    os.makedirs("videos", exist_ok=True)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(fps), "-i", f"{tmpd}/f%05d.png", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", "videos/mach_sweep.mp4"], check=True)
    np.savetxt("videos/mach_sweep_table.txt", np.array([[d["M"], d["res"], d["so"], sg.billig(d["M"])[0], d["k"], 1 / sg.billig(d["M"])[1], d["pw"], pitot(d["M"])] for d in D]), header="M residual standoff billig_standoff k0(0.4R) billig_k0 p_wall pitot")
    shutil.rmtree(tmpd); print("wrote videos/mach_sweep.mp4")
