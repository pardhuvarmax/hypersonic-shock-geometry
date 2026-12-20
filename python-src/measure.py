"""Erf-pipeline measurement of one solution: stand-off, kappa0 vs physical smoothing length, GCV, scatter."""
import numpy as np
import shockgeom as sg, shockloc as sl
from compare_loc import kappa0_phys, scatter

ELL_FLOOR = 0.10   # below ~0.1 R the erf/midpoint estimators disagree (bias), so the automatic choice is floored here
CV_GRID = np.geomspace(ELL_FLOOR, 0.6, 12)
ELLS = (0.10, 0.20, 0.40)   # smoothing lengths in units of R (scale-space view, proposal 5.5.2)

def cv_scale(pts, folds=5):
    """K-fold cross-validated smoothing length (physical, R), searched on [ELL_FLOOR, 0.6]. Mirror copies of a
    point are held out together so the symmetric half-curve cannot leak into the training set."""
    from scipy.interpolate import make_smoothing_spline
    n = len(pts); P = np.vstack([pts[::-1] * [1, -1], pts]); orig = np.r_[np.arange(n)[::-1], np.arange(n)]
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; best = (np.inf, ELL_FLOOR)
    for ell in CV_GRID:
        err = 0.0
        for k in range(folds):
            te = (orig % folds) == k; tr = ~te
            sx = make_smoothing_spline(s[tr], P[tr, 0], lam=ell**4 / 10); sy = make_smoothing_spline(s[tr], P[tr, 1], lam=ell**4 / 10)
            err += np.mean((sx(s[te]) - P[te, 0]) ** 2 + (sy(s[te]) - P[te, 1]) ** 2)
        if err < best[0]: best = (err, ell)
    return best[1]

def kappa0_robust(pts, ell, c=4.0, win=12, iters=8):
    """kappa0 from an outlier-resistant smoothing spline: iteratively reweighted (Tukey bisquare) version of the same
    spline as compare_loc.kappa0_phys (same lam = ell^4/10, same mirrored curve). The weight of a point falls to ~0
    when its distance from the current fit exceeds c x (local median of that distance over +-win points), so the
    noise level is local (flank points are noisier than nose points). Returns (kappa0, stand-off, n_downweighted).
    c = 4 repairs a lone mislocalised point (hc_char_192 at y = 0.083) but also moves clean runs at ell <= 0.2 R by up
    to ~0.18 (hc_char_48, grid_48); c >= 8 leaves clean runs alone but no longer repairs hc_char_192. See README."""
    from scipy.interpolate import make_smoothing_spline
    P = np.vstack([pts[::-1] * [1, -1], pts]); N = len(P); n = len(pts)
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]; lam = ell**4 / 10.0; w = np.ones(N)
    for _ in range(iters):
        sx, sy = make_smoothing_spline(s, P[:, 0], w=w, lam=lam), make_smoothing_spline(s, P[:, 1], w=w, lam=lam)
        r = np.hypot(sx(s) - P[:, 0], sy(s) - P[:, 1])
        m = np.array([np.median(r[max(0, i - win): i + win + 1]) for i in range(N)])
        u = r / np.maximum(c * m, 1e-12); wn = np.where(u < 1, (1 - u**2) ** 2, 1e-3)
        if np.allclose(wn, w, atol=1e-3): break
        w = wn
    ss = np.linspace(s[0], s[-1], 2000)
    x1, y1, x2, y2 = sx.derivative(1)(ss), sy.derivative(1)(ss), sx.derivative(2)(ss), sy.derivative(2)(ss)
    k = (x1 * y2 - y1 * x2) / (x1**2 + y1**2) ** 1.5; i = np.argmin(np.abs(sy(ss)))
    return abs(k[i]), float(-sx(ss[i]) - 1.0), int((w[n:] < 0.5).sum())

def measure(path, method="erf", **loc_kw):
    Nt, Nr, M, f = sg.load(path)
    up = f["y"][:, 0] >= 0          # full-plane runs: use the upper half only (no-op for half-plane runs)
    f = {k: v[up] for k, v in f.items()}
    rr = np.hypot(f["x"], f["y"]); jj = np.max(np.nonzero(f["rho"][0] > 2.0)[0]); hr = rr[0][jj + 1] - rr[0][jj]
    pts, dg = sl.localise_all(f, Nr, method=method, return_diag=True, **loc_kw)
    out = {"Mach": M, "Nt": Nt, "Nr": Nr, "npts": len(pts), "scatter_h": scatter(pts, hr)}
    for e in ELLS: out[f"k0_{e:.2f}"] = kappa0_phys(pts, e)[0]
    for e in ELLS: out[f"k0r_{e:.2f}"], _, out[f"nd_{e:.2f}"] = kappa0_robust(pts, e)   # outlier-resistant companions (c = 4)
    out["ell_cv"] = cv_scale(pts); out["k0_cv"] = kappa0_phys(pts, out["ell_cv"])[0]
    out["standoff"] = kappa0_phys(pts, 0.2)[1]
    d_b, rc_b = sg.billig(M); out["billig_standoff"], out["billig_k0"] = d_b, 1 / rc_b
    out["w_over_h"] = float(np.median(dg["w_over_h"])) if method == "erf" else np.nan
    mk = (np.abs(pts[:, 1]) < 1.5) & (pts[:, 0] < 0)
    out["shape_rms"] = float(np.sqrt(np.mean((pts[mk, 0] - sg.billig_curve(M, pts[mk, 1])) ** 2)))
    return out, pts

def curvature_profile(pts, ell):
    _, _, (sx, sy, s) = kappa0_phys(pts, ell)
    ss = np.linspace(s[0], s[-1], 800)
    x1, y1, x2, y2 = sx.derivative(1)(ss), sy.derivative(1)(ss), sx.derivative(2)(ss), sy.derivative(2)(ss)
    return sy(ss), (x1 * y2 - y1 * x2) / (x1**2 + y1**2) ** 1.5
