#!/usr/bin/env python3
"""Shock-fitted Chebyshev solver for the blunt-body flow over a circular cylinder (inviscid, perfect gas).

Independent check on the shock-capturing results: the bow shock is a boundary of the domain, moved by the exact
Rankine-Hugoniot relations, so there is no captured profile, no localiser and no smoothing length. The curvature at the
apex follows from the spectral derivative of the fitted shock radius: kappa0 = (Rs - Rs'') / Rs^2 at theta = 0.

Domain: r from the wall (1) to the shock Rs(theta, t), |theta| <= thmax measured from the upstream stagnation line, with
thmax chosen so that the flow leaves supersonically. Variables P = ln p, S = ln p - gamma ln rho, u (radial), v (polar);
free stream rho = p = 1. Explicit SSP-RK3 to steady state; characteristic wall and shock conditions; exponential filter.

usage: shockfit.py M [Nz Nth thmax_deg]"""
import sys, numpy as np
G = 1.4

def cheb(n):
    x = np.cos(np.pi * np.arange(n + 1) / n); c = np.r_[2, np.ones(n - 1), 2] * (-1) ** np.arange(n + 1)
    X = np.tile(x, (n + 1, 1)).T; D = np.outer(c, 1 / c) / (X - X.T + np.eye(n + 1)); return x, D - np.diag(D.sum(1))
def filt(n, alpha=36.0, order=12):
    x = np.cos(np.pi * np.arange(n + 1) / n); V = np.cos(np.outer(np.arccos(x), np.arange(n + 1)))
    return V @ np.diag(np.exp(-alpha * (np.arange(n + 1) / n) ** order)) @ np.linalg.inv(V)
def billig(M): return .386 * np.exp(4.67 / M**2), 1.386 * np.exp(1.8 / (M - 1) ** .75)
def pitot(M):  # stagnation pressure behind the normal shock / free-stream static pressure
    return ((G + 1) ** 2 * M * M / (4 * G * M * M - 2 * (G - 1))) ** (G / (G - 1)) * (1 - G + 2 * G * M * M) / (G + 1)

def solve(M, Nz=16, Nth=32, thmax=60.0, tol=1e-10, itmax=400000, cfl=0.5, order=12, verbose=False, start=None):
    c1 = np.sqrt(G); U = M * c1; tm = np.radians(thmax)
    xz, Dz = cheb(Nz); z = (1 + xz) / 2; Dz = 2 * Dz; xt, Dt = cheb(Nth); th = tm * xt; Dt = Dt / tm   # z[0] = shock, z[-1] = wall
    Fz, Ft = filt(Nz, order=order), filt(Nth, order=order).T; DtT = Dt.T; Z = z[:, None]; T = th[None, :]
    d, rc = billig(M); u1, v1 = -U * np.cos(th), U * np.sin(th)

    def rh(h, W):   # post-shock state for normal shock speed W (positive outward)
        R = 1 + h; t = (Dt @ h) / R; nr = 1 / np.sqrt(1 + t * t); nt = -t * nr
        un1 = u1 * nr + v1 * nt; ut1 = -u1 * nt + v1 * nr; q = W - un1; m2 = (q / c1) ** 2
        p = 1 + 2 * G / (G + 1) * (m2 - 1); r = (G + 1) * m2 / ((G - 1) * m2 + 2); un = W - q / r
        return p, r, un, ut1, nr, nt
    if start is None:   # Billig's hyperbola for the shock, linear state from shock to a Newtonian wall
        mu = np.arcsin(1 / M); xs = lambda y: -(1 + d) + rc / np.tan(mu) ** 2 * (np.sqrt(1 + (y * np.tan(mu) / rc) ** 2) - 1)
        R = np.full_like(th, 1 + d)
        for _ in range(200): R = .5 * R + .5 * np.hypot(xs(R * np.sin(th)), R * np.sin(th))
        h = R - 1; p, r, un, ut, nr, nt = rh(h, 0 * h); p0 = pitot(M); pw = np.maximum(p0 * np.cos(th) ** 2, .05 * p0)
        S0 = np.log(p0) - G * np.log(r[Nth // 2] * (p0 / p[Nth // 2]) ** (1 / G)); rw = np.exp((np.log(pw) - S0) / G)
        vw = np.sign(th) * np.sqrt(np.maximum(2 * G / (G - 1) * (p0 / np.exp((np.log(p0) - S0) / G) - pw / rw), 0))
        us, vs = un * nr - ut * nt, un * nt + ut * nr; mix = lambda a, b: Z * a + (1 - Z) * b
        Q = np.array([mix(np.log(p), np.log(pw)), mix(np.log(p) - G * np.log(r), S0), mix(us, 0), mix(vs, vw)])
    else: h, Q = start
    W = 0 * h

    def rhs(h, Q, W):
        R = 1 + h; hth = Dt @ h; nr = 1 / np.sqrt(1 + (hth / R) ** 2); ht = W / nr; r = 1 + Z * h
        P, S, u, v = Q; qz = np.einsum("ij,kjl->kil", Dz, Q) / h; qt = Q @ DtT - (Z * hth) * qz
        a2 = G * np.exp(P - (P - S) / G); por = a2 / G; w = v / r; conv = u - Z * ht
        d_ = qz[2] + u / r + qt[3] / r
        return ht, np.array([-(conv * qz[0] + w * qt[0] + G * d_), -(conv * qz[1] + w * qt[1]),
                             -(conv * qz[2] + w * qt[2] - v * w + por * qz[0]), -(conv * qz[3] + w * qt[3] + u * w + por * qt[0] / r)])

    def bc(h, Q, W):
        P, S, u, v = Q; p = np.exp(P[-1]); r = np.exp((P[-1] - S[-1]) / G); z_ = np.sqrt(G * p * r)       # wall
        P[-1] = np.log(p - z_ * u[-1]); u[-1] = 0
        p, r = np.exp(P[0]), np.exp((P[0] - S[0]) / G); z_ = np.sqrt(G * p * r)                            # shock
        _, _, _, _, nr, nt = rh(h, W); J = p + z_ * (u[0] * nr + v[0] * nt)
        for _ in range(3):
            f = lambda w: (lambda a: a[0] + z_ * a[2] - J)(rh(h, w))
            f0 = f(W); e = 1e-6 * U; W = W - f0 * e / (f(W + e) - f0)
        p, r, un, ut, nr, nt = rh(h, W); P[0] = np.log(p); S[0] = np.log(p) - G * np.log(r); u[0] = un * nr - ut * nt; v[0] = un * nt + ut * nr
        return Q, W
    Q, W = bc(h, Q.copy(), W); hist = []
    dz, dth = (z[0] - z[1]), th[0] - th[1]
    for it in range(itmax):
        if it % 20 == 0:
            a = np.sqrt(G * np.exp(Q[0] - (Q[0] - Q[1]) / G)); r = 1 + Z * h
            # Chebyshev spacing is finest at the ends; use the local spacing there
            sz = np.gradient(-z)[:, None] * h; st = np.gradient(-th)[None, :] * r
            dt = cfl / np.max((np.abs(Q[2]) + 1.3 * a) / sz + (np.abs(Q[3]) + a) / st)
        k0, k = rhs(h, Q, W); h1 = h + dt * k0; Q1, W1 = bc(h1, Q + dt * k, W)
        k0, k = rhs(h1, Q1, W1); h2 = .75 * h + .25 * (h1 + dt * k0); Q2, W2 = bc(h2, .75 * Q + .25 * (Q1 + dt * k), W1)
        k0, k = rhs(h2, Q2, W2); h3 = h / 3 + 2 / 3 * (h2 + dt * k0); Q3 = Q / 3 + 2 / 3 * (Q2 + dt * k)
        Q3 = Fz @ Q3 @ Ft; h3 = Ft.T @ h3
        Q3, W3 = bc(h3, Q3, W2); res = np.abs(W3).max() / U; h, Q, W = h3, Q3, W3
        if not np.isfinite(res) or h.min() < .05: raise FloatingPointError(f"M={M} diverged at {it}")
        if verbose and it % 2000 == 0: print(it, f"{res:.2e}", flush=True)
        if it % 2000 == 0:   # stop at tol or when the residual has reached its (filter-limited) floor
            if it and (res < tol or (res < 1e-5 and abs(res / last - 1) < 2e-3)): break
            last = res
    i0 = Nth // 2; h2nd = Dt @ (Dt @ h); R0 = 1 + h[i0]; p, u, v = np.exp(Q[0]), Q[2], Q[3]; rho = np.exp((Q[0] - Q[1]) / G)
    a = np.sqrt(G * p / rho); H = a**2 / (G - 1) + .5 * (u * u + v * v); H1 = c1**2 / (G - 1) + .5 * U * U
    return dict(M=M, Nz=Nz, Nth=Nth, thmax=thmax, it=it, res=res, standoff=h[i0], kappa0=(R0 - h2nd[i0]) / R0**2, p0=p[-1, i0] / pitot(M) - 1,
                sym=np.abs(h - h[::-1]).max(), Herr=np.abs(H / H1 - 1).max(), dSwall=np.abs(Q[1][-1] - Q[1][-1, i0]).max(), mout=float((np.abs(v) / a)[:, 0].min()),
                bill_d=d, bill_k=1 / rc), (th, h, z, Q)

if __name__ == "__main__":
    a = sys.argv[1:]; o, _ = solve(float(a[0]), *(int(x) for x in a[1:3]), **({"thmax": float(a[3])} if len(a) > 3 else {}), verbose=True); print(o)
