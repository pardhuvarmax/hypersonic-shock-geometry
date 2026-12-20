"""Stage-2 sub-cell shock localisation along the local normal (proposal 5.3).

Estimators (all start from a coarse per-ray guess and sample density by interpolation
along the pressure-gradient normal at 2m+1 points over +-m*h):
  'grad'  : old estimator - max radial density gradient on the grid ray (shockgeom.localise)
  'mid'   : rho(xi*) = (rho_down + rho_up)/2, linear interpolation between samples
  'erf'   : least-squares fit of rho = (r1+r2)/2 + (r2-r1)/2 erf((xi-xi*)/w), free r1,r2,xi*,w
"""
import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.optimize import least_squares
from scipy.special import erf

import shockgeom as sg


def _interps(f):
    x, y = f["x"].ravel(), f["y"].ravel()
    # mirror across y=0 so the stagnation line is interior to the interpolant
    X = np.r_[x, x]; Y = np.r_[y, -y]
    R = np.r_[f["rho"].ravel(), f["rho"].ravel()]
    P = np.r_[f["p"].ravel(), f["p"].ravel()]
    return LinearNDInterpolator(np.c_[X, Y], R), LinearNDInterpolator(np.c_[X, Y], P)


def _coarse(f, Nr):
    """Per-ray coarse position, local radial spacing h and validity (bow shock present)."""
    Nt = f["rho"].shape[0]
    r = np.hypot(f["x"], f["y"])
    out = []
    for i in range(Nt):
        rho, rr = f["rho"][i], r[i]
        g = -np.gradient(rho, rr)
        j = int(np.argmax(g * (rho > 1.5)))
        # outermost strong gradient (the shock) rather than inner features
        thr = 0.5 * g.max()
        jj = Nr - 2
        while jj > 1 and g[jj] < thr:
            jj -= 1
        j = jj
        jump = rho[max(j - 3, 0)] / max(rho[min(j + 3, Nr - 1)], 1e-9)
        h = 0.5 * (rr[min(j + 1, Nr - 1)] - rr[max(j - 1, 0)])
        out.append((j, rr[j], h, jump, np.arctan2(f["y"][i][j], -f["x"][i][j])))
    return out


def localise_all(f, Nr, m=6, method="erf", rmax=None, return_diag=False, max_theta_deg=100.0, rmax_frac=0.8, min_jump=1.5, normal="grad"):
    """normal: "grad" = -grad p (default, as before); "radial" = the grid ray itself (no cross-ray sampling).
    Rays are used only where a resolved bow shock exists: theta<=max_theta_deg, r_shock<=rmax_frac*rmax, density jump>=min_jump."""
    rho_i, p_i = _interps(f)
    co = _coarse(f, Nr)
    rmax = rmax or np.hypot(f["x"], f["y"]).max()
    pts, wh, sig, th = [], [], [], []
    for i, (j, rs, h, jump, ang) in enumerate(co):
        if rs > rmax_frac * rmax or jump < min_jump or ang > np.radians(max_theta_deg):
            continue  # no resolved bow shock on this ray
        c = np.array([-rs * np.cos(ang), rs * np.sin(ang)])
        # normal: -grad p, central difference of the interpolated pressure
        d = 1.5 * h
        gx = (p_i(c[0] + d, c[1]) - p_i(c[0] - d, c[1])) / (2 * d)
        gy = (p_i(c[0], c[1] + d) - p_i(c[0], c[1] - d)) / (2 * d)
        n = -np.array([gx, gy], dtype=float)
        if not np.all(np.isfinite(n)) or np.hypot(*n) == 0:
            continue
        n /= np.hypot(*n)
        if n[0] > 0:  # upstream is -x at the stagnation line, never +x
            n = -n
        if normal == "radial":
            n = np.array([-np.cos(ang), np.sin(ang)])   # outward grid ray (upstream is outward)
        xi = np.linspace(-m * h, m * h, 2 * m + 1)
        q = c[None, :] + xi[:, None] * n[None, :]
        rho = rho_i(q[:, 0], q[:, 1])
        if not np.all(np.isfinite(rho)):
            continue
        # n points upstream: xi>0 upstream (low density), xi<0 downstream (high density)
        r_dn, r_up = rho[:3].mean(), rho[-3:].mean()
        if method == "mid":
            tgt = 0.5 * (r_dn + r_up)
            k = np.nonzero((rho[:-1] - tgt) * (rho[1:] - tgt) <= 0)[0]
            if len(k) == 0:
                continue
            k = k[np.argmin(np.abs(xi[k] - 0))]
            xs = xi[k] + (tgt - rho[k]) / (rho[k + 1] - rho[k]) * (xi[k + 1] - xi[k])
            w_, s_ = np.nan, np.nan
        else:
            def res(a):
                r1, r2, xs_, w = a
                return 0.5 * (r1 + r2) + 0.5 * (r2 - r1) * erf((xi - xs_) / w) - rho
            a0 = [r_dn, r_up, 0.0, 0.5 * h]
            sol = least_squares(res, a0, bounds=([0, 0, -m * h, 0.02 * h], [np.inf, np.inf, m * h, 4 * h]))
            xs, w_ = sol.x[2], sol.x[3]
            J = sol.jac
            try:
                cov = np.linalg.inv(J.T @ J) * (2 * sol.cost / max(len(xi) - 4, 1))
                s_ = np.sqrt(abs(cov[2, 2]))
            except np.linalg.LinAlgError:
                s_ = np.nan
        pts.append(c + xs * n); wh.append(w_ / h); sig.append(s_ / h); th.append(ang)
    pts = np.array(pts)
    if return_diag:
        return pts, dict(w_over_h=np.array(wh), sigma_xi=np.array(sig), theta=np.array(th))
    return pts


def old_points(f, Nr, rmax=None, max_theta_deg=100.0, rmax_frac=0.8, min_jump=1.5):
    """Old gradient-max estimator restricted to the same valid rays, for a like-for-like comparison."""
    allp = sg.localise(f, Nr)
    co = _coarse(f, Nr)
    rmax = rmax or np.hypot(f["x"], f["y"]).max()
    keep = [i for i, (j, rs, h, jump, ang) in enumerate(co) if not (rs > rmax_frac * rmax or jump < min_jump or ang > np.radians(max_theta_deg))]
    return allp[keep]
