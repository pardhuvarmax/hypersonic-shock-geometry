#!/usr/bin/env python3
"""Full-plane unsteady-wake video (runs/fw_192, scripts/run_fullwake.sh): 384x480 cells over the whole cylinder (the 192x480 grid mirrored), HLLE + van Albada,
time accurate, seeded with a small asymmetric perturbation. Panels: density, numerical schlieren, asymmetry map |rho(x,y) - rho(x,-y)|/rho and live graphs of the
wake asymmetry index and the transverse force on the cylinder. Inviscid: any shedding is numerical/inviscid-instability, not physical vortex shedding.
usage: python -I python-src/make_video_fullwake.py [fps] [workers] -> videos/full_wake.mp4"""
import sys, os, glob, shutil, subprocess, tempfile
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from multiprocessing import Pool
fps = int(sys.argv[1]) if len(sys.argv) > 1 else 20; nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 12
RUN = os.environ.get("RUN", "fw_192"); GRIDRUN = RUN if os.path.exists(f"runs/{RUN}/sol.dat") else "hef_192_seed"
files = sorted(glob.glob(f"runs/{RUN}/snaps/s*.bin")); G = 1.4
with open(f"runs/{GRIDRUN}/sol.dat") as fh: Nt, Nr = [int(x) for x in fh.readline().split()[-4:-2]]
S = np.loadtxt(f"runs/{GRIDRUN}/sol.dat", comments="#"); X, Y = S[:, 0].reshape(Nt, Nr), S[:, 1].reshape(Nt, Nr); Rr = np.hypot(X, Y)
MI = Nt - 1 - np.arange(Nt);   # cell centres sit at (i+1/2) dtheta, so the mirror of cell i is Nt-1-i
wake = (X > 0.8) & (Rr < 3.5)
def read(fn):
    with open(fn, "rb") as fh:
        nt, nr = np.frombuffer(fh.read(8), dtype=np.int32); t = np.frombuffer(fh.read(8), dtype=np.float64)[0]
        a = np.frombuffer(fh.read(), dtype=np.float32).reshape(4, nt, nr).astype(float)
    return t, a
def grad(a):
    xi, yi = np.gradient(X, axis=0), np.gradient(Y, axis=0); xj, yj = np.gradient(X, axis=1), np.gradient(Y, axis=1); J = xi * yj - xj * yi
    gx = (np.gradient(a, axis=0) * yj - np.gradient(a, axis=1) * yi) / J; gy = (-np.gradient(a, axis=0) * xj + np.gradient(a, axis=1) * xi) / J
    return np.hypot(gx, gy)
def hist1(fn):
    t, a = read(fn); rho, p = a[0], a[3]; asym = np.sqrt(np.mean(((rho - rho[MI]) / rho)[wake] ** 2)) * 100
    th = 2 * np.pi * np.arange(Nt) / Nt; nx, ny = X[:, 0] / Rr[:, 0], Y[:, 0] / Rr[:, 0]; ds = 2 * np.pi / Nt
    fx, fy = -np.sum(p[:, 0] * nx) * ds, -np.sum(p[:, 0] * ny) * ds
    return t, asym, fy, fx
def frame(args):
    k, H, tmpd = args; t, a = read(files[k]); rho, u, v, p = a; T, AS, FY, FX = H
    plt.style.use("dark_background"); fig = plt.figure(figsize=(19.2, 10.8), dpi=100)
    gs = GridSpec(3, 4, figure=fig, height_ratios=[1, 1, 0.85], hspace=0.4, wspace=0.26, left=0.04, right=0.985, top=0.92, bottom=0.07)
    th = np.linspace(0, 2 * np.pi, 200)
    def fld(ax, q, cmap, vmin, vmax, title, xl, yl, cb=True):
        Xc, Yc, Q = (np.vstack([A, A[:1]]) for A in (X, Y, q)); pc = ax.pcolormesh(Xc, Yc, Q, cmap=cmap, vmin=vmin, vmax=vmax, shading="auto", rasterized=True)
        ax.fill(np.cos(th), np.sin(th), color="0.8"); ax.set(xlim=xl, ylim=yl, aspect=1, title=title); ax.tick_params(labelsize=8)
        if cb: plt.colorbar(pc, ax=ax, shrink=0.75, pad=0.01)
    fld(fig.add_subplot(gs[0:2, 0:2]), rho, "viridis", 0.2, 6, "density \u03c1/\u03c1\u221e  (full plane, 384\u00d7480 cells)", (-2.5, 4), (-3, 3))
    asy = np.abs(rho - rho[MI]) / rho
    fld(fig.add_subplot(gs[0, 2:4]), np.log10(1 + grad(rho) / 0.3), "inferno", 0, 1.6, "numerical schlieren of the wake", (0.5, 4), (-1.6, 1.6))
    fld(fig.add_subplot(gs[1, 2:4]), np.log10(asy + 1e-9), "magma", -6, -0.5, "log\u2081\u2080 of the asymmetry  |\u03c1(x,y) \u2212 \u03c1(x,\u2212y)| / \u03c1   (\u22126 = mirror-symmetric to round-off)", (0.5, 4), (-1.6, 1.6))
    a1 = fig.add_subplot(gs[2, 0:2]); a1.semilogy(T, np.maximum(AS, 1e-6), c="0.3", lw=0.7); a1.semilogy(T[:k + 1], np.maximum(AS[:k + 1], 1e-6), c="tab:cyan", lw=2); a1.plot(T[k], max(AS[k], 1e-6), "o", c="w")
    a1.set(xlim=(0, T[-1]), xlabel="time t", ylabel="rms asymmetry in the wake, %", title="wake asymmetry index (x > 0.8, r < 3.5)", ylim=(1e-4, 1e2))
    a2 = fig.add_subplot(gs[2, 2:4]); a2.plot(T, FY / np.abs(FX), c="0.3", lw=0.7); a2.plot(T[:k + 1], (FY / np.abs(FX))[:k + 1], c="tab:orange", lw=2); a2.plot(T[k], (FY / np.abs(FX))[k], "o", c="w")
    a2.set(xlim=(0, T[-1]), xlabel="time t", ylabel="F_y / |F_x|", title="transverse pressure force on the cylinder (relative to drag)")
    fig.suptitle(f"Does the inviscid wake go asymmetric?   Mach 6, full plane, HLLE + van Albada, seeded perturbation 10\u207b\u00b3   |   t = {t:5.2f}", fontsize=15, y=0.965)
    fig.savefig(f"{tmpd}/f{k:05d}.png"); plt.close(fig); return k
if __name__ == "__main__":
    with Pool(nproc) as p: h = p.map(hist1, files)
    H = tuple(np.array(c) for c in zip(*h)); print("history", len(files), "t_end", H[0][-1], "asym end %.3g%%" % H[1][-1], "Fy/Fx end %.3g" % (H[2] / abs(H[3]))[-1], flush=True)
    tmpd = tempfile.mkdtemp(prefix="fvid_", dir=os.environ.get("TMPDIR", "/tmp")); sel = [int(x) for x in os.environ["FRAMES"].split(",")] if os.environ.get("FRAMES") else range(len(files))
    with Pool(nproc) as p: p.map(frame, [(k, H, tmpd) for k in sel])
    if os.environ.get("FRAMES"): print("test frames in", tmpd); sys.exit(0)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(fps), "-i", f"{tmpd}/f%05d.png", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", "videos/full_wake.mp4"], check=True)
    np.savetxt("videos/full_wake_history.txt", np.c_[H[0], H[1], H[2], H[3]], header="t wake_asym_rms_pct F_y F_x"); shutil.rmtree(tmpd); print("wrote videos/full_wake.mp4")
