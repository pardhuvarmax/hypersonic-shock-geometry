#!/usr/bin/env python3
"""Convert an OpenFOAM shockFluid case (latest or given time) to the init-run sol.dat format so shockloc/measure apply.
Units: OpenFOAM run has p_inf=1, T_inf=1, a_inf=1 (rho_inf=1.4); euler2d has rho_inf=1, p_inf=1, a_inf=sqrt(1.4).
=> rho/1.4, U*sqrt(1.4), p unchanged. Cell order of blockMesh (theta-major, radial fastest) == euler2d (i theta, j radial).
usage: to_sol.py CASEDIR OUT.dat Mach Nt_half Nr [time]"""
import sys, os, re, numpy as np
case, out, M, Nt, Nr = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
def times(c): return sorted((d for d in os.listdir(c) if re.fullmatch(r"[0-9.e+-]+", d) and os.path.exists(f"{c}/{d}/p") or re.fullmatch(r"[0-9.e+-]+", d) and os.path.exists(f"{c}/{d}/C")), key=float)
t = sys.argv[6] if len(sys.argv) > 6 else times(case)[-1]
def read(name, vec=False):
    tt = t if os.path.exists(f"{case}/{t}/{name}") else [d for d in times(case) if os.path.exists(f"{case}/{d}/{name}")][-1]   # cell centres exist only at the latest time
    txt = open(f"{case}/{tt}/{name}").read()
    m = re.search(r"internalField\s+nonuniform\s+List<(?:scalar|vector)>\s*\n?(\d+)\s*\n?\(", txt)
    if not m:
        m2 = re.search(r"internalField\s+uniform\s+(.*?);", txt); raise SystemExit(f"{name}: uniform field {m2.group(1) if m2 else '?'}")
    n = int(m.group(1)); body = txt[m.end():]
    if vec:
        vals = re.findall(r"\(([^()]+)\)", body[: body.index("\n)\n") if "\n)\n" in body else len(body)])[:n]
        return np.array([[float(x) for x in v.split()] for v in vals])
    return np.array(body.split("\n)")[0].split(), dtype=float)[:n]
p, T, U, C = read("p"), read("T"), read("U", True), read("C", True)
R = 8314.462618 / 11640.3                    # gas constant of the tutorial gas; gamma = 1.4
rho = p / (R * T) / 1.4
sc = np.sqrt(1.4)
assert len(p) == 2 * Nt * Nr, f"cell count {len(p)} != {2*Nt*Nr}"
with open(out, "w") as f:
    f.write(f"# Nt Nr Mach rmax {2*Nt} {Nr} {M} {4.0 if M < 8 else 5.0}\n# x y rho u v p   (OpenFOAM time {t})\n")
    for k in range(len(p)): f.write(f"{C[k,0]:.8e} {C[k,1]:.8e} {rho[k]:.8e} {U[k,0]*sc:.8e} {U[k,1]*sc:.8e} {p[k]:.8e}\n")
print(f"wrote {out} from time {t}: rho range {rho.min():.3f}..{rho.max():.3f}, p {p.min():.3f}..{p.max():.1f}")
