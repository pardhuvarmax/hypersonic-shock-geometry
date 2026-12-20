#!/usr/bin/env python3
"""Ray-to-ray jitter of the front shock: rms (about a smooth curve) of the post-shock plateau density (percent) and of the
mass-conserving radial shock position (cell units h), over the front rays with |y| < ymax. usage: jitter.py run [run ...]"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import shockgeom as sg, shockloc as sl
def jitter(path, ymax=1.5):
    Nt, Nr, M, f = sg.load(path); up = f["y"][:, 0] >= 0; f = {k: v[up] for k, v in f.items()}
    co = sl._coarse(f, Nr); r = np.hypot(f["x"], f["y"]); Y, pos, pl, H = [], [], [], []
    for i, (j, rs, h, jump, ang) in enumerate(co):
        y = rs * np.sin(ang)
        if y > ymax: break
        q = f["rho"][i][j - 6:j + 7]; rr = r[i][j - 6:j + 7]; dn, up_ = q[:3].mean(), q[-3:].mean()
        e = np.r_[rr[0] - (rr[1] - rr[0]) / 2, 0.5 * (rr[1:] + rr[:-1]), rr[-1] + (rr[-1] - rr[-2]) / 2]
        pos.append(e[0] + np.sum((q - up_) / (dn - up_) * np.diff(e))); pl.append(dn); Y.append(y); H.append(h)
    Y, pos, pl = map(np.array, (Y, pos, pl)); h = np.mean(H)
    dpos = (pos - np.polyval(np.polyfit(Y**2, pos, 3), Y**2)) / h; dpl = pl - np.polyval(np.polyfit(Y**2, pl, 3), Y**2)
    return dict(n=len(Y), plateau_pct=100 * dpl.std() / pl.mean(), pos_h=dpos.std(), corr=float(np.corrcoef(dpos, dpl)[0, 1]))
if __name__ == "__main__":
    for p in sys.argv[1:]:
        d = jitter(f"runs/{p}/sol.dat"); print(f"{p:22s} n={d['n']:3d}  plateau jitter {d['plateau_pct']:.2f}%  position jitter {d['pos_h']:.3f} h  corr {d['corr']:+.2f}")
