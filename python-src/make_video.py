#!/usr/bin/env python3
"""Render a multi-view video from time-accurate snapshots (runs/<case>/snaps/*.bin, written by euler2d with GLOBALDT=1 SNAP=dt).
usage: python -I python-src/make_video.py <case> [fps] [workers]   ->  videos/<case>.mp4
Panels: density (full plane), Mach number, numerical schlieren, nose zoom, stagnation-line profile, and live histories of the
shock stand-off, stagnation wall pressure and stagnation curvature (erf pipeline, l = 0.4 R) against their reference values."""
import sys, os, glob, shutil, subprocess, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from multiprocessing import Pool
import shockgeom as sg
from measure import measure
case = sys.argv[1]; fps = int(sys.argv[2]) if len(sys.argv) > 2 else 20; nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 12
G = 1.4; M = 6.0; UINF = M * np.sqrt(G)
Nt, Nr, _, f0 = sg.load(f"runs/{case}/sol.dat"); X, Y = f0["x"], f0["y"]
R = np.hypot(X, Y)
BIL_D, BIL_RC = sg.billig(6); BIL_K = 1 / BIL_RC
PITOT = ((G + 1) ** 2 * M ** 2 / (4 * G * M ** 2 - 2 * (G - 1))) ** (G / (G - 1)) * (1 - G + 2 * G * M ** 2) / (G + 1)
files = sorted(glob.glob(f"runs/{case}/snaps/s*.bin"))
def read(fn):
    with open(fn, "rb") as fh:
        nt, nr = np.frombuffer(fh.read(8), dtype=np.int32); t = np.frombuffer(fh.read(8), dtype=np.float64)[0]
        a = np.frombuffer(fh.read(), dtype=np.float32).reshape(4, nt, nr).astype(float)
    return t, a[0], a[1], a[2], a[3]
def standoff(rho):  # stagnation ray (i=0): outermost crossing of the mid density between free stream and plateau
    r = R[0]; q = rho[0]
    j = len(q) - 2
    while j > 0 and q[j] < 1.5: j -= 1
    if j <= 2: return np.nan
    hi = q[max(0, j - 6):j + 1].max(); mid = 0.5 * (1.0 + hi)
    while j < len(q) - 2 and q[j + 1] > mid: j += 1
    t = (q[j] - mid) / (q[j] - q[j + 1]); return r[j] + t * (r[j + 1] - r[j]) - 1.0
def metrics(fn):
    t, rho, u, v, p = read(fn); k4 = k2 = np.nan
    tmp = tempfile.NamedTemporaryFile("w", suffix=".dat", delete=False)
    try:
        tmp.write(f"# Nt Nr Mach rmax {Nt} {Nr} {M} 4.0\n# x y rho u v p\n")
        np.savetxt(tmp, np.c_[X.ravel(), Y.ravel(), rho.ravel(), u.ravel(), v.ravel(), p.ravel()], fmt="%.7e"); tmp.close()
        o, _ = measure(tmp.name); k4 = o["k0_0.40"]; k2 = o["k0_0.20"]
    except Exception: pass
    finally:
        try: os.unlink(tmp.name)
        except Exception: pass
    return t, standoff(rho), p[0, 0], k4, k2
def grad(a):
    xi, yi = np.gradient(X, axis=0), np.gradient(Y, axis=0); xj, yj = np.gradient(X, axis=1), np.gradient(Y, axis=1); J = xi * yj - xj * yi
    gx = (np.gradient(a, axis=0) * yj - np.gradient(a, axis=1) * yi) / J; gy = (-np.gradient(a, axis=0) * xj + np.gradient(a, axis=1) * xi) / J
    return np.hypot(gx, gy)
def mir(a, sign=1): return np.vstack([a[::-1], a])   # lower half = mirror image, ordered so that neighbouring rays touch across y = 0
XM, YM = np.vstack([X[::-1], X]), np.vstack([-Y[::-1], Y])
def frame(args):
    k, hist, tmpd = args; t, rho, u, v, p = read(files[k]); T, SO, PW, K4, K2 = hist
    a = np.sqrt(G * p / rho); mach = np.hypot(u, v) / a; sch = np.log10(1 + grad(rho) / 0.4)
    plt.style.use("dark_background"); fig = plt.figure(figsize=(19.2, 10.8), dpi=100); gs = GridSpec(3, 4, figure=fig, height_ratios=[1, 1, 0.95], hspace=0.38, wspace=0.28, left=0.04, right=0.985, top=0.93, bottom=0.07)
    th = np.linspace(0, 2 * np.pi, 200)
    def field(ax, q, cmap, vmin, vmax, title, xl=(-2.2, 3.4), yl=(-2.6, 2.6), cb=True):
        pc = ax.pcolormesh(XM, YM, mir(q), cmap=cmap, vmin=vmin, vmax=vmax, shading="auto", rasterized=True)
        ax.fill(np.cos(th), np.sin(th), color="0.8"); ax.set(xlim=xl, ylim=yl, aspect=1, title=title); ax.tick_params(labelsize=8)
        if cb: plt.colorbar(pc, ax=ax, shrink=0.75, pad=0.01)
        return pc
    axA = fig.add_subplot(gs[0:2, 0:2]); field(axA, rho, "viridis", 0.5, 6.0, "density  \u03c1/\u03c1\u221e", xl=(-2.2, 3.6), yl=(-2.7, 2.7))
    axA.contour(XM, YM, mir(rho), levels=[3.0], colors="w", linewidths=0.7)
    axB = fig.add_subplot(gs[0, 2:4]); field(axB, mach, "turbo", 0, 8, "Mach number", xl=(-2.2, 3.6), yl=(-1.8, 1.8))
    axC = fig.add_subplot(gs[1, 2]); field(axC, sch, "inferno", 0, 1.6, "numerical schlieren  log(1+|\u2207\u03c1|/0.4)", xl=(-2.0, 2.0), yl=(-2.0, 2.0), cb=False)
    axD = fig.add_subplot(gs[1, 3]); field(axD, rho, "magma", 0.5, 6.0, "nose zoom (density)", xl=(-1.7, -0.9), yl=(-0.45, 0.45), cb=False)
    r = R[0] - 1; axE = fig.add_subplot(gs[2, 0]); axE.plot(r, rho[0], c="c", lw=1.6); axE.axhline((G + 1) * M ** 2 / ((G - 1) * M ** 2 + 2), c="gray", ls=":", lw=0.9)
    axE.axvline(BIL_D, c="orange", ls="--", lw=0.9); axE.text(BIL_D + 0.01, 5.6, "Billig", color="orange", fontsize=8); axE.set(xlim=(0, 1.2), ylim=(0, 6.5), xlabel="distance from wall r\u22121", ylabel="\u03c1", title="stagnation-line density")
    def live(ax, y, ref, lab, yl, title, col):
        ax.plot(T, y, c=col, lw=0.6, alpha=0.25); ax.plot(T[:k + 1], y[:k + 1], c=col, lw=1.6); ax.plot(T[k], y[k], "o", c="w", ms=4)
        if ref is not None: ax.axhline(ref, c="orange", ls="--", lw=0.9)
        ax.set(xlim=(0, T[-1]), ylim=yl, xlabel="time t  (R = \u03c1\u221e = p\u221e = 1)", ylabel=lab, title=title)
    live(fig.add_subplot(gs[2, 1]), SO, BIL_D, "\u0394/R", (0.2, 1.0), "shock stand-off  (dashed: Billig 0.4395)", "lime")
    live(fig.add_subplot(gs[2, 2]), PW, PITOT, "p_wall", (0, 70), f"wall pressure  (dashed: Rayleigh pitot {PITOT:.1f})", "violet")
    axH = fig.add_subplot(gs[2, 3]); live(axH, K4, BIL_K, "\u03ba\u2080 R", (0, 0.9), "curvature \u03ba\u2080 (\u2113=0.4R red, 0.2R gold; Billig 0.421)", "tomato"); axH.plot(T[:k + 1], K2[:k + 1], c="gold", lw=0.8, alpha=0.7)
    ft = t * UINF / 2
    if os.environ.get("SWITCH"):
        for a_ in fig.axes[-3:]: a_.axvline(float(os.environ["SWITCH"]), c="0.6", ls=":", lw=0.8)
        fig.text(0.5, 0.945, f"first order until t = {os.environ['SWITCH']} (dotted line), then second order", ha="center", fontsize=11, color="0.7")
    fig.suptitle(f"Mach 6 flow over a cylinder   |   Euler equations, HLLE + van Albada, {Nt}\u00d7{Nr} cells   |   t = {t:5.2f}   ({ft:4.1f} flow-throughs)", fontsize=15, y=0.975)
    fig.savefig(f"{tmpd}/f{k:05d}.png"); plt.close(fig); return k
if __name__ == "__main__":
    tmpd = tempfile.mkdtemp(prefix="vid_", dir=os.environ.get("TMPDIR", "/tmp"))
    with Pool(nproc) as pool:
        h = pool.map(metrics, files); hist = tuple(np.array(c) for c in zip(*h)); print("metrics done", len(files), "snapshots, t_end", hist[0][-1], flush=True)
        pool.close()
    sel = [int(x) for x in os.environ['FRAMES'].split(',')] if os.environ.get('FRAMES') else range(len(files))
    with Pool(nproc) as pool: pool.map(frame, [(k, hist, tmpd) for k in sel])
    if os.environ.get('FRAMES'): print('test frames in', tmpd); sys.exit(0)
    os.makedirs("videos", exist_ok=True)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(fps), "-i", f"{tmpd}/f%05d.png", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", f"videos/{case}.mp4"], check=True)
    np.savetxt(f"videos/{case}_history.txt", np.c_[hist], header="t standoff p_wall kappa0(0.4R) kappa0(0.2R)")
    shutil.rmtree(tmpd); print("wrote", f"videos/{case}.mp4")
