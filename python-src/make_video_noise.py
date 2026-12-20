#!/usr/bin/env python3
"""Noise-floor video: a smooth Billig-like shock with kappa0 = 0.433 gets random position noise sigma (in cell heights h) that grows from 0 to 0.15 h;
the distribution of the measured stagnation curvature (same spline estimator as the study) is shown live for l = 0.1, 0.2, 0.4 R.
Common random numbers: the same 300 noise draws are scaled by sigma, so the histograms morph instead of flickering.  usage: python -I python-src/make_video_noise.py [fps] [workers] -> videos/noise_floor.mp4"""
import sys, os, shutil, subprocess, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from multiprocessing import Pool
from compare_loc import kappa0_phys
fps = int(sys.argv[1]) if len(sys.argv) > 1 else 20; nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 12
ELLS = (0.1, 0.2, 0.4); H = 0.00383; NDRAW = 300; K0 = 0.433
b = np.arcsin(1 / 6); Rc = 1 / K0; D = 0.447
ys = np.load("videos/_noise_ys.npy") if os.path.exists("videos/_noise_ys.npy") else None
if ys is None:
    from measure import measure
    ys = measure("runs/hc_char_192/sol.dat")[1][:, 1]; os.makedirs("videos", exist_ok=True); np.save("videos/_noise_ys.npy", ys)
xs_true = -(1 + D - Rc / np.tan(b) ** 2 * (np.sqrt(1 + (ys * np.tan(b) / Rc) ** 2) - 1))
Z = np.random.default_rng(7).normal(size=(NDRAW, len(ys)))
SIG = np.r_[np.linspace(0, 0.15, 100), np.full(25, 0.15)]
def stats(sig):
    return np.array([[kappa0_phys(np.c_[xs_true + sig * H * z, ys], e)[0] for e in ELLS] for z in Z])
def frame(args):
    k, ALL, tmpd, SD = args; sig = SIG[k]; A = ALL[k]
    plt.style.use("dark_background"); fig = plt.figure(figsize=(19.2, 10.8), dpi=100)
    gs = GridSpec(2, 3, figure=fig, height_ratios=[1, 0.9], hspace=0.33, wspace=0.18, left=0.05, right=0.985, top=0.88, bottom=0.08)
    ax0 = fig.add_subplot(gs[0, 0:2]); ex = xs_true + sig * H * Z[0]
    ax0.plot(ys, (ex - xs_true) / H, ".", c="tab:cyan", ms=5); ax0.axhline(0, c="w", lw=0.6)
    ax0.set(xlabel="y / R along the shock", ylabel="position error  (x \u2212 x_true) / h", ylim=(-0.6, 0.6), xlim=(0, ys.max()), title=f"one noisy realisation: shock-position error \u03c3 = {sig:.3f} h   (h = 0.0038 R, the 192\u00d7480 cell)")
    ax1 = fig.add_subplot(gs[0, 2]); ax1.plot(-xs_true, ys, c="0.6", lw=1.2, label="true shock (\u03ba\u2080 = 0.433)"); ax1.plot(-ex, ys, c="tab:cyan", lw=0.5)
    ax1.set(xlabel="\u2212x / R", ylabel="y / R", title="the curve the spline sees (error \u00d7 1, invisible)"); ax1.legend(fontsize=8, frameon=False, loc="lower right")
    axs = [fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
    ax2 = axs[0]; cols = ["tomato", "gold", "tab:green"]; bins = np.linspace(0, 1.1, 56)
    for i, e in enumerate(ELLS): ax2.hist(A[:, i], bins=bins, histtype="stepfilled", alpha=0.35, color=cols[i]); ax2.hist(A[:, i], bins=bins, histtype="step", color=cols[i], lw=1.6, label=f"\u2113 = {e} R:  {A[:, i].mean():.2f} \u00b1 {A[:, i].std():.2f}")
    ax2.axvline(K0, c="w", ls=":", lw=1); ax2.set(xlim=(0, 1.1), ylim=(0, NDRAW * 0.5), xlabel="measured \u03ba\u2080 R", ylabel="draws (of 300)", title="distribution of the measured stagnation curvature (dotted: truth 0.433)"); ax2.legend(fontsize=10, frameon=False, loc="upper left")
    p = np.mean(A[:, 0] <= 0.19) * 100; ax2.text(0.98, 0.95, f"P(\u03ba\u2080(0.1R) \u2264 0.19) = {p:.0f} %", transform=ax2.transAxes, ha="right", va="top", fontsize=11)
    ax3 = axs[1]
    for i, e in enumerate(ELLS): ax3.plot(SIG[:k + 1], SD[:k + 1, i], c=cols[i], lw=2, label=f"\u2113 = {e} R"); ax3.plot(SIG, SD[:, i], c=cols[i], lw=0.6, alpha=0.25)
    for s_, lab in ((0.05, "HLLE-level noise"), (0.12, "HLLC-level noise")): ax3.axvline(s_, c="0.6", ls="--", lw=0.8); ax3.text(s_ + 0.002, 0.33, lab, rotation=90, va="top", fontsize=9, color="0.75")
    ax3.set(xlim=(0, 0.15), ylim=(0, 0.35), xlabel="position noise \u03c3 / h", ylabel="standard deviation of measured \u03ba\u2080 R", title="measurement scatter against noise"); ax3.legend(fontsize=10, frameon=False, loc="upper left")
    ax4 = fig.add_subplot(gs[1, 2]); ax4.axis("off")
    ax4.text(0, 0.95, "Why \u03ba\u2080 at small smoothing length\nis not trustworthy", fontsize=14, va="top", weight="bold")
    ax4.text(0, 0.72, "Curvature is a second derivative of a noisy\nshock position. The scatter grows roughly as \u2113^(\u22125/2):\nsmoothing 4\u00d7 shorter, scatter about\n30\u00d7 larger for the same noise.\n\nAt HLLE-level noise (0.05 h) a 0.1 R\nspline still scatters by about \u00b10.15;\nat HLLC-level noise (0.12 h) by about\n\u00b10.30, and one draw in five lands below\n0.19, which looks like a 'low \u03ba\u2080' result\neven though the true shock is exactly\nBillig-like.", fontsize=11.5, va="top", linespacing=1.4)
    fig.suptitle("How much position noise can the curvature measurement tolerate?   Monte Carlo on a smooth shock, same estimator as the study", fontsize=15, y=0.955)
    fig.savefig(f"{tmpd}/f{k:05d}.png"); plt.close(fig); return k
if __name__ == "__main__":
    u = np.unique(SIG)
    with Pool(nproc) as p: S = p.map(stats, u)
    idx = {round(s, 6): i for i, s in enumerate(u)}; ALL = [S[idx[round(s, 6)]] for s in SIG]; SD = np.array([a.std(0) for a in ALL])
    print("MC done; sd at 0.05h:", SD[np.argmin(abs(SIG - 0.05))], "at 0.12h:", SD[np.argmin(abs(SIG - 0.12))], flush=True)
    tmpd = tempfile.mkdtemp(prefix="nvid_", dir=os.environ.get("TMPDIR", "/tmp")); sel = [int(x) for x in os.environ["FRAMES"].split(",")] if os.environ.get("FRAMES") else range(len(SIG))
    with Pool(nproc) as p: p.map(frame, [(k, ALL, tmpd, SD) for k in sel])
    if os.environ.get("FRAMES"): print("test frames in", tmpd); sys.exit(0)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(fps), "-i", f"{tmpd}/f%05d.png", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", "videos/noise_floor.mp4"], check=True)
    shutil.rmtree(tmpd); print("wrote videos/noise_floor.mp4")
