#!/usr/bin/env python3
"""Wake-damage video: time-accurate HLLC (reference) against HLLC + shear-wave diffusion everywhere and sensor-gated (t=2, t=20), 96x240.
Needs runs/wv_{hllc,shear,s2,s20}/snaps (scripts/run_wakevideo.sh).  usage: python -I python-src/make_wakevideo.py [fps] [workers] -> videos/wake_damage.mp4
Maps show (rho - rho_HLLC)/rho_HLLC at equal physical time. Right-hand graphs: rms relative difference in the wake (x>0, r<3) and in front of the body (x<0),
with a control curve = HLLC compared with itself 0.1 time units earlier, i.e. the size of the difference that comes from the unsteady wake merely moving."""
import sys, os, glob, shutil, subprocess, tempfile
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from multiprocessing import Pool
fps = int(sys.argv[1]) if len(sys.argv) > 1 else 20; nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 12
RUNS = [("shear", "shear diffusion everywhere", "tab:red"), ("s2", "sensor-gated, t = 2", "tab:orange"), ("s20", "sensor-gated, t = 20", "tab:blue")]
files = {n: sorted(glob.glob(f"runs/wv_{n}/snaps/s*.bin")) for n in ["hllc"] + [r[0] for r in RUNS]}
K = min(len(v) for v in files.values())
def read(fn):
    with open(fn, "rb") as fh:
        nt, nr = np.frombuffer(fh.read(8), dtype=np.int32); t = np.frombuffer(fh.read(8), dtype=np.float64)[0]
        a = np.frombuffer(fh.read(), dtype=np.float32).reshape(4, nt, nr).astype(float)
    return t, a[0]
sol = np.loadtxt("runs/wv_hllc/sol.dat", comments="#"); Nt, Nr = [int(x) for x in open("runs/wv_hllc/sol.dat").readline().split()[-4:-2]]
X, Y = sol[:, 0].reshape(Nt, Nr), sol[:, 1].reshape(Nt, Nr); R = np.hypot(X, Y)
wake, front = (X > 0) & (R < 3), X < 0
XM, YM = np.vstack([X[::-1], X]), np.vstack([-Y[::-1], Y]); mir = lambda a: np.vstack([a[::-1], a])
rms = lambda d, m: 100 * np.sqrt(np.mean(d[m] ** 2))
def curves(_):
    pass
def hist():
    T = np.zeros(K); W = {r[0]: np.zeros(K) for r in RUNS}; F = {r[0]: np.zeros(K) for r in RUNS}; C = np.full(K, np.nan); CF = np.full(K, np.nan)
    back = 4  # snapshot spacing 0.025 -> 0.1 time units
    for k in range(K):
        t, h = read(files["hllc"][k]); T[k] = t
        for n, _, _ in RUNS:
            _, b = read(files[n][k]); d = (b - h) / h; W[n][k] = rms(d, wake); F[n][k] = rms(d, front)
        if k >= back: _, h0 = read(files["hllc"][k - back]); d = (h0 - h) / h; C[k] = rms(d, wake); CF[k] = rms(d, front)
    return T, W, F, C, CF
def frame(args):
    k, H, tmpd = args; T, W, F, C, CF = H; t, h = read(files["hllc"][k])
    plt.style.use("dark_background"); fig = plt.figure(figsize=(19.2, 10.8), dpi=100)
    gs = GridSpec(2, 5, figure=fig, height_ratios=[1.1, 1], width_ratios=[1, 1, 1, 1, 0.045], hspace=0.28, wspace=0.12, left=0.04, right=0.975, top=0.9, bottom=0.07)
    th = np.linspace(0, 2 * np.pi, 200)
    def mp(ax, q, cmap, vmin, vmax, title, cb):
        pc = ax.pcolormesh(XM, YM, mir(q), cmap=cmap, vmin=vmin, vmax=vmax, shading="auto", rasterized=True); ax.fill(np.cos(th), np.sin(th), color="0.8")
        ax.set(xlim=(-2, 3.5), ylim=(-2.2, 2.2), aspect=1, title=title); ax.set_title(title, fontsize=11); ax.tick_params(labelsize=8)
        if cb: plt.colorbar(pc, cax=cb)
    mp(fig.add_subplot(gs[0, 0]), h, "viridis", 0.5, 6, "HLLC density \u03c1/\u03c1\u221e (reference; scale 0.5\u20136)", None)
    for i, (n, lab, _) in enumerate(RUNS):
        _, b = read(files[n][k]); mp(fig.add_subplot(gs[0, i + 1]), (b - h) / h, "RdBu_r", -0.5, 0.5, f"{lab}\n(\u03c1 \u2212 \u03c1_HLLC)/\u03c1_HLLC", fig.add_subplot(gs[0, 4]) if i == 2 else None)
    def live(ax, curve, title, ymax, ctrl):
        for n, lab, c in RUNS: ax.plot(T, curve[n], c=c, lw=0.6, alpha=0.3); ax.plot(T[:k + 1], curve[n][:k + 1], c=c, lw=1.8, label=lab)
        ax.plot(T, ctrl, c="0.6", lw=0.6, alpha=0.3); ax.plot(T[:k + 1], ctrl[:k + 1], c="0.8", lw=1.2, ls="--", label="control: HLLC vs HLLC 0.1 earlier")
        ax.axvline(T[k], c="w", lw=0.5, alpha=0.6); ax.axvline(1.5, c="0.5", lw=0.6, ls=":"); ax.set(xlim=(0, T[-1]), ylim=(0, ymax), xlabel="time t", ylabel="rms difference, %", title=title)
    a1 = fig.add_subplot(gs[1, 0:2]); live(a1, W, "wake  (x > 0, r < 3)", 25, C); a1.legend(loc="upper left", fontsize=9, frameon=False)
    a2 = fig.add_subplot(gs[1, 2:5]); live(a2, F, "front of the body  (x < 0)", 4, CF)
    a2.text(1.55, 0.15, "second order from here on (dotted line: t = 1.5)", color="0.6", fontsize=8)
    fig.suptitle(f"Does shear-wave diffusion damage the wake?   Mach 6 cylinder, HLLC + van Albada + characteristic reconstruction, 96\u00d7240   |   t = {t:4.2f}", fontsize=15, y=0.965)
    fig.savefig(f"{tmpd}/f{k:05d}.png"); plt.close(fig); return k
if __name__ == "__main__":
    H = hist(); print("history done", K, flush=True)
    tmpd = tempfile.mkdtemp(prefix="wvid_", dir=os.environ.get("TMPDIR", "/tmp"))
    sel = [int(x) for x in os.environ["FRAMES"].split(",")] if os.environ.get("FRAMES") else range(K)
    with Pool(nproc) as p: p.map(frame, [(k, H, tmpd) for k in sel])
    if os.environ.get("FRAMES"): print("test frames in", tmpd); sys.exit(0)
    os.makedirs("videos", exist_ok=True)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(fps), "-i", f"{tmpd}/f%05d.png", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", "videos/wake_damage.mp4"], check=True)
    T, W, F, C, CF = H; np.savetxt("videos/wake_damage_history.txt", np.c_[T, W["shear"], W["s2"], W["s20"], C, F["shear"], F["s2"], F["s20"], CF], header="t wake_shear wake_s2 wake_s20 wake_control front_shear front_s2 front_s20 front_control (rms %)")
    shutil.rmtree(tmpd); print("wrote videos/wake_damage.mp4")
