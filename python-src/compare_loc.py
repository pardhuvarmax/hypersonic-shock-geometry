"""Compare shock-localisation estimators on finished solutions (physical smoothing lengths)."""
import sys, numpy as np
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import shockgeom as sg, shockloc as sl
from scipy.interpolate import make_smoothing_spline

KB = 1 / sg.billig(6)[1]

def kappa0_phys(pts, ell):
    """kappa at the stagnation point with spline smoothing length `ell` (physical, in R); ell=None -> GCV."""
    P = np.vstack([pts[::-1] * [1, -1], pts])
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
    lam = None if ell is None else ell**4 / 10.0
    sx, sy = make_smoothing_spline(s, P[:, 0], lam=lam), make_smoothing_spline(s, P[:, 1], lam=lam)
    ss = np.linspace(s[0], s[-1], 2000)
    x1, y1, x2, y2 = sx.derivative(1)(ss), sy.derivative(1)(ss), sx.derivative(2)(ss), sy.derivative(2)(ss)
    k = (x1 * y2 - y1 * x2) / (x1**2 + y1**2) ** 1.5
    i = np.argmin(np.abs(sy(ss)))
    return abs(k[i]), float(-sx(ss[i]) - 1.0), (sx, sy, s)

def scatter(pts, hr):
    """rms distance of points from a heavily smoothed (ell=0.3) curve, in radial cell sizes."""
    _, _, (sx, sy, s) = kappa0_phys(pts, 0.3)
    P = np.vstack([pts[::-1] * [1, -1], pts])
    d = np.hypot(sx(s) - P[:, 0], sy(s) - P[:, 1])
    return np.sqrt(np.mean(d**2)) / hr

def run(name, path, Nt_full=None):
    Nt, Nr, M, f = sg.load(path)
    if Nt_full: f = {k: v[:Nt // 2] for k, v in f.items()}   # full-plane run: use the upper half
    rr = np.hypot(f["x"], f["y"]); j0 = int(np.argmax(f["rho"][0] > 2.0 * 1.0 * 0 + 2.0)) if False else None
    hr = np.median(np.diff(rr[0])[np.argmax(f["rho"][0] > 2.0) - 3 : np.argmax(f["rho"][0] > 2.0) + 3]) if False else None
    # radial spacing at the stagnation-line shock
    jj = np.max(np.nonzero(f["rho"][0] > 2.0)[0]); hr = rr[0][jj + 1] - rr[0][jj]
    print(f"== {name}  (Nr={Nr}, radial cell at shock h={hr:.4f})")
    print(f"   {'estimator':10s} {'N':>4s} {'scatter/h':>9s} {'standoff':>8s} | kappa0 at ell=0.05  0.10  0.20  0.40   GCV (ell_gcv)")
    for tag, getp in (("grad", lambda: sl.old_points(f, Nr)),
                      ("mid", lambda: sl.localise_all(f, Nr, method="mid")),
                      ("erf", lambda: sl.localise_all(f, Nr, method="erf"))):
        pts = getp()
        ks = [kappa0_phys(pts, e)[0] for e in (0.05, 0.10, 0.20, 0.40)]
        kg, so, _ = kappa0_phys(pts, None)
        so = kappa0_phys(pts, 0.2)[1]
        print(f"   {tag:10s} {len(pts):4d} {scatter(pts, hr):9.3f} {so:8.4f} | {ks[0]:6.3f} {ks[1]:5.3f} {ks[2]:5.3f} {ks[3]:5.3f}   {kg:6.3f}")
    pts, dg = sl.localise_all(f, Nr, method="erf", return_diag=True)
    print(f"   erf: median shock width w/h = {np.median(dg['w_over_h']):.2f}, median sigma_xi/h = {np.nanmedian(dg['sigma_xi']):.3f}")

if __name__ == "__main__":
    for name, c in (("48x120 HLLE vA (conv.)", "grid_48"), ("96x240 HLLE vA (conv.)", "long_hlle_va"),
                    ("192x480 baseline (plateau)", "grid_192"), ("192x480 char recon", "v_char"), ("192x480 symfo8", "v_symfo8")):
        run(name, f"runs/{c}/sol.dat")
    print(f"Billig kappa0 = {KB:.4f}")
