#!/usr/bin/env python3
"""Shock-fitted reference against the captured runs and Billig, and the eight-offset ensemble. MODE=bw|color
Reads results/shockfit_sweep.csv, videos/mach_sweep_table.txt and runs/gm_*, runs/off8_*; writes the figure
figures/<mode>/11_fitted_reference.pdf and, once, results/gridmach_table.csv and paper/tab_fitted.tex, tab_gridmach.tex, tab_offset.tex."""
import csv, os, sys, pathlib; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import shockgeom as sg
from measure import measure
MODE = os.environ.get("MODE", "bw"); BW = MODE == "bw"; out = pathlib.Path("figures") / MODE
plt.rcParams.update({"font.size": 8, "savefig.bbox": "tight", "axes.spines.top": False, "axes.spines.right": False})
F = {float(r["M"]): {k: float(v) for k, v in r.items()} for r in csv.DictReader(open("results/shockfit_sweep.csv")) if (r["Nz"], r["Nth"]) == ("16", "32")}
Ms = sorted(F); fd = np.array([F[m]["standoff"] for m in Ms]); fk = np.array([F[m]["kappa0"] for m in Ms]); S = np.loadtxt("videos/mach_sweep_table.txt")
def last_res(r): return float(open(f"runs/{r}/residual.log").read().split()[-1])
rows = []
names = [f"gm_M{M}_{n}" for M in (10, 12, 20) for n in (48, 96, 192)] + [f"off8_{k}" for k in range(8)]
for r in names:
    if not os.path.exists(f"runs/{r}/sol.dat"): continue
    o, _ = measure(f"runs/{r}/sol.dat"); o["run"] = r; o["residual"] = last_res(r); rows.append(o)
keys = ["run", "Mach", "Nt", "Nr", "residual", "standoff", "k0_0.10", "k0_0.20", "k0_0.40", "k0_cv", "ell_cv", "scatter_h", "shape_rms"]
with open("results/gridmach_table.csv", "w", newline="") as f:
    w = csv.DictWriter(f, keys, extrasaction="ignore"); w.writeheader(); w.writerows({k: (f"{o[k]:.6g}" if isinstance(o[k], float) else o[k]) for k in keys} for o in rows)

# ---- compact fits to the fitted solutions (gamma = 1.4, circular cylinder, 3 <= M <= 100), same functional forms as Billig
fD = lambda m, a, b, c: a * np.exp(b / m**c); fR = lambda m, a, b, c: a * np.exp(b / (m - 1) ** c); x = np.array(Ms)
pD, _ = curve_fit(fD, x, fd, p0=(.377, 4.67, 2)); pR, _ = curve_fit(fR, x, 1 / fk, p0=(2, .5, 1))
print("standoff fit", pD, "max rel err", np.abs(fD(x, *pD) / fd - 1).max()); print("Rc fit", pR, "max rel err", np.abs(fR(x, *pR) * fk - 1).max())

with open("paper/tab_fitted.tex", "w") as f:
    for M in Ms:
        o = F[M]; s = S[S[:, 0] == M]; d_b, k_b = o["bill_d"], o["bill_k"]
        cap = "--- & ---" if not len(s) else (f"{s[0,2]:.4f} & {s[0,4]:.3f}" if s[0, 1] < 1e-3 else f"[{s[0,2]:.4f}] & [{s[0,4]:.3f}]")
        f.write(f"{M:g} & {o['standoff']:.4f} & {d_b:.4f} & ${(lambda z: '0.0' if abs(z) < .05 else f'{z:+.1f}')(100*(d_b/o['standoff']-1))}$ & {o['kappa0']:.4f} & {k_b:.4f} & ${100*(k_b/o['kappa0']-1):+.1f}$ & {cap}\\\\\n")
with open("paper/tab_gridmach.tex", "w") as f:
    for M in (10, 12, 20):
        for o in rows:
            if not o["run"].startswith(f"gm_M{M}_"): continue
            q = (lambda s: s) if o["residual"] < 1e-3 else (lambda s: f"[{s}]")
            f.write(f"{M} & ${o['Nt']}\\times{o['Nr']}$ & {o['residual']:.0e} & ".replace("e-0", "e-").replace("e+00", "") + q(f"{o['standoff']:.4f}") + f" & ${100*(o['standoff']/F[M]['standoff']-1):+.2f}$ & " + q(" / ".join(f"{o[k]:.3f}" for k in keys[6:9])) + f" & ${100*(o['k0_0.40']/F[M]['kappa0']-1):+.1f}$\\\\\n")
E8 = [o for o in rows if o["run"].startswith("off8_")]; tr = F[6.0]
if len(E8) == 8:
    with open("paper/tab_offset.tex", "w") as f:
        for q, t in (("standoff", tr["standoff"]), ("k0_0.10", tr["kappa0"]), ("k0_0.20", tr["kappa0"]), ("k0_0.40", tr["kappa0"]), ("k0_cv", tr["kappa0"])):
            v = np.array([o[q] for o in E8]); nm = {"standoff": "$\\Delta/R$", "k0_cv": "$\\kz$, CV"}.get(q) or f"$\\kz$, $\\ell={float(q[3:]):.1f}R$"
            p = 4 if q == "standoff" else 3; f.write(f"{nm} & {v.min():.{p}f}--{v.max():.{p}f} & {v.mean():.{p}f} & {v.std(ddof=1):.{p}f} & ${v.mean()-t:+.{p}f}$\\\\\n")
            print(nm, v.round(4), "mean", v.mean(), "sd", v.std(ddof=1), "true", t)
        print("residuals", [f"{o['residual']:.0e}" for o in E8])

c = dict(f="k", b=".55", s="k") if BW else dict(f="#1f4e9c", b="#c0392b", s="#2a8f5b")
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.6)); mm = np.geomspace(3, 40, 200); bl = np.array([sg.billig(m) for m in mm]); k = x <= 30
ax[0].plot(mm, 1 / bl[:, 1], "--", c=c["b"], label="Billig"); ax[0].plot(x[k], fk[k], "-o", ms=3, c=c["f"], label="shock-fitted")
ok = S[:, 1] < 1e-3; ax[0].plot(S[ok, 0], S[ok, 4], "s", ms=4, mfc="none", c=c["s"], label="captured, converged"); ax[0].plot(S[~ok, 0], S[~ok, 4], "x", ms=4, c=c["s"], label="captured, not converged")
ax[0].set(xscale="log", xlabel="$M_\\infty$", ylabel="$\\kappa_0 R$", title="(a) stagnation curvature", xlim=(2.9, 35)); ax[0].legend(fontsize=6, frameon=False)
fk6 = lambda m: np.interp(m, x, fd); fin = np.array([sg.billig(m)[0] for m in Ms])
ax[1].axhline(0, c=c["f"], lw=1); ax[1].plot(x[k], 100 * (fin[k] / fd[k] - 1), "--", c=c["b"], label="Billig"); ax[1].plot(S[ok, 0], 100 * (S[ok, 2] / fk6(S[ok, 0]) - 1), "s", ms=4, mfc="none", c=c["s"], label="captured, converged")
ax[1].plot(S[~ok, 0], 100 * (S[~ok, 2] / fk6(S[~ok, 0]) - 1), "x", ms=4, c=c["s"], label="captured, not converged"); ax[1].set(xscale="log", xlabel="$M_\\infty$", ylabel="deviation from fitted (%)", title="(b) stand-off distance", xlim=(2.9, 35)); ax[1].legend(fontsize=6, frameon=False)
for a in ax[:2]: a.set_xticks([3, 5, 10, 20, 30], ["3", "5", "10", "20", "30"]); a.minorticks_off()
if E8:
    ko = np.array([int(o["run"][-1]) / 8 for o in E8])
    for q, mk, lab in (("k0_0.10", "x", "$\\ell=0.1R$"), ("k0_0.20", "^", "$\\ell=0.2R$"), ("k0_0.40", "o", "$\\ell=0.4R$")): ax[2].plot(ko, [o[q] for o in E8], mk + ":", ms=4, lw=.6, mfc="none", label=lab, c={"x": "k", "^": ".45", "o": "k"}[mk] if BW else {"x": "#c77d1a", "^": "#7a4ea3", "o": "#2a8f5b"}[mk])
    ax[2].axhline(tr["kappa0"], c=c["f"], lw=1, label="shock-fitted"); ax[2].set(xlabel="grid offset (cells)", ylabel="$\\kappa_0 R$", title="(c) eight grid offsets, $M=6$", ylim=(0, 0.95)); ax[2].legend(fontsize=6, frameon=False, ncol=2, loc="upper center")
fig.tight_layout(); fig.savefig(out / "11_fitted_reference.pdf")
if not BW: fig.savefig("figures/png/11_fitted_reference.png", dpi=160)
