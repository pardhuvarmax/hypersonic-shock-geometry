"""Shock-geometry pipeline (proposal ch.5, simplified): localise -> smooth -> curvature."""
import numpy as np
from scipy.interpolate import make_smoothing_spline

G = 1.4


def billig(M):
    d = 0.386 * np.exp(4.67 / M**2)
    rc = 1.386 * np.exp(1.8 / (M - 1) ** 0.75)
    return d, rc


def billig_curve(M, y):
    """Hyperbola (3.18); returns x (body centre -> freestream is -x here)."""
    d, rc = billig(M)
    b = np.arcsin(1 / M)
    x = 1 + d - rc / np.tan(b) ** 2 * (np.sqrt(1 + (y * np.tan(b) / rc) ** 2) - 1)
    return -x


def load(path):
    with open(path) as f:
        h = f.readline().split()
    Nt, Nr, M = int(h[-4]), int(h[-3]), float(h[-2])
    d = np.loadtxt(path)
    return Nt, Nr, M, {k: d[:, n].reshape(Nt, Nr) for n, k in enumerate("x y rho u v p".split())}


def localise(f, Nr):
    """Stage 2: max radial density gradient with parabolic sub-cell refinement, per ray."""
    r = np.hypot(f["x"], f["y"])
    pts = []
    for i in range(f["rho"].shape[0]):
        rho, rr = f["rho"][i], r[i]
        g = -np.gradient(rho, rr)  # density falls outward across the shock
        # outermost significant jump: scan outside-in for the first strong gradient
        thr = 0.5 * np.max(g)
        j = Nr - 2
        while j > 1 and g[j] < thr:
            j -= 1
        while j < Nr - 2 and g[j + 1] > g[j]:
            j += 1
        a, b, c = g[j - 1], g[j], g[j + 1]
        off = 0.5 * (a - c) / (a - 2 * b + c) if (a - 2 * b + c) != 0 else 0
        off = np.clip(off, -1, 1)
        rs = rr[j] + off * (rr[j + 1] - rr[j] if off > 0 else rr[j] - rr[j - 1])
        th = np.arctan2(f["y"][i][j], -f["x"][i][j])
        pts.append((-rs * np.cos(th), rs * np.sin(th)))
    return np.array(pts)


def curvature(pts, ell_cells=4, h=None, nmax=None):
    """Stages 3-5: mirror, arc-length parametrise, smoothing spline, signed curvature.
    ell_cells sets the smoothing length (lam ~ ell^4)."""
    P = np.vstack([pts[::-1] * [1, -1], pts])  # full curve, symmetric about y=0
    # drop duplicate sample at the join is unnecessary (rays are offset from y=0)
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
    h = h or np.median(np.diff(s))
    lam = (ell_cells * h) ** 4 / 1.0e1
    sx, sy = make_smoothing_spline(s, P[:, 0], lam=lam), make_smoothing_spline(s, P[:, 1], lam=lam)
    ss = np.linspace(s[0], s[-1], 800)
    x1, y1, x2, y2 = sx.derivative(1)(ss), sy.derivative(1)(ss), sx.derivative(2)(ss), sy.derivative(2)(ss)
    kappa = (x1 * y2 - y1 * x2) / (x1**2 + y1**2) ** 1.5
    return ss, sx(ss), sy(ss), kappa


def summarise(path, ells=(2, 4, 8)):
    Nt, Nr, M, f = load(path)
    pts = localise(f, Nr)
    d_b, rc_b = billig(M)
    standoff = -pts[0, 0] - 1.0  # nearest ray to stagnation line
    out = {"Mach": M, "Nt": Nt, "Nr": Nr, "standoff": standoff, "billig_standoff": d_b}
    for ell in ells:
        ss, x, y, k = curvature(pts, ell)
        out[f"kappa0_ell{ell}"] = abs(k[np.argmin(np.abs(y))])
    out["billig_kappa0"] = 1 / rc_b
    # shape error vs Billig hyperbola over |y|<=1.5R
    m = (np.abs(pts[:, 1]) < 1.5) & (pts[:, 0] < 0)
    out["shape_rms_vs_billig"] = float(np.sqrt(np.mean((pts[m, 0] - billig_curve(M, pts[m, 1])) ** 2)))
    return out, pts, f


def write_vtk(path, out):
    """Legacy VTK structured grid of cell-centred data (points = cell centres) for ParaView."""
    Nt, Nr, M, f = load(path)
    with open(out, "w") as o:
        o.write("# vtk DataFile Version 3.0\ncylinder\nASCII\nDATASET STRUCTURED_GRID\n")
        o.write(f"DIMENSIONS {Nr} {Nt} 1\nPOINTS {Nt*Nr} float\n")
        for i in range(Nt):
            for j in range(Nr):
                o.write(f"{f['x'][i,j]:.6e} {f['y'][i,j]:.6e} 0\n")
        o.write(f"POINT_DATA {Nt*Nr}\n")
        T = f["p"] / f["rho"]
        mach = np.hypot(f["u"], f["v"]) / np.sqrt(G * f["p"] / f["rho"])
        for name, a in (("rho", f["rho"]), ("p", f["p"]), ("T", T), ("Mach", mach)):
            o.write(f"SCALARS {name} float 1\nLOOKUP_TABLE default\n")
            o.write("\n".join(f"{v:.6e}" for v in a.ravel()) + "\n")
