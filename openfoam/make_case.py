#!/usr/bin/env python3
"""Generate an OpenFOAM-14 shockFluid (Kurganov central scheme) case for the Mach-M cylinder bow shock,
same geometry/grid family as euler2d.c in this repository: half annulus R=1..rmax, exponential radial stretching
(sigma=2), symmetry planes at theta=0 and pi, slip wall, freestream outer arc for theta<90 deg and
zero-gradient outflow for theta>90 deg.
usage: make_case.py CASEDIR Mach Nt_half Nr endTime maxCo limiter(vanAlbada|vanLeer|Minmod|SuperBee) [fluxScheme]"""
import sys, os, shutil, math

case, M, Nt, Nr, endT, maxCo, lim = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), sys.argv[7]
flux = sys.argv[8] if len(sys.argv) > 8 else "Kurganov"
TUT = os.environ["WM_PROJECT_DIR"] + "/tutorials/shockFluid/obliqueShock"
rmax = 4.0 if M < 8 else 5.0
sigma = 2.0
HDR = lambda cls, loc, obj: f"""FoamFile
{{
    format      ascii;
    class       {cls};
    location    "{loc}";
    object      {obj};
}}
"""
shutil.rmtree(case, ignore_errors=True)
for d in ("0", "constant", "system"): os.makedirs(f"{case}/{d}")
for f in ("constant/physicalProperties", "constant/momentumTransport", "system/fvSolution"):
    shutil.copy(f"{TUT}/{f}", f"{case}/{f}")      # nondimensional gas: gamma 1.4, a = 1 at T = 1; inviscid (mu = 0)

# ---- blockMesh: two 90-degree blocks; radial grading ratio last/first = exp(sigma (N-1)/N) matches euler2d.c
h = 0.05
ratio = math.exp(sigma * (Nr - 1) / Nr)
c45, s45 = math.cos(math.pi / 4), math.sin(math.pi / 4)
V = []   # vertices: z=+h set 0..5, z=-h set 6..11
pts = [(-1, 0), (-rmax, 0), (0, rmax), (0, 1), (1, 0), (rmax, 0)]   # P0 Q0 Q1 P1 P2 Q2
for z in (h, -h):
    for (x, y) in pts: V.append(f"({x} {y} {z})")
def arc(a, b, x, y, z): return f"    arc {a} {b} ({x:.9f} {y:.9f} {z})"
edges = []
for off, z in ((0, h), (6, -h)):
    edges += [arc(off + 0, off + 3, -c45, s45, z), arc(off + 1, off + 2, -rmax * c45, rmax * s45, z),
              arc(off + 3, off + 4, c45, s45, z), arc(off + 2, off + 5, rmax * c45, rmax * s45, z)]
bm = HDR("dictionary", "system", "blockMeshDict") + f"""
convertToMeters 1;

vertices
(
    {chr(10).join('    ' + v for v in V).strip()}
);

blocks
(
    hex (0 1 2 3 6 7 8 9)    ({Nr} {Nt} 1) simpleGrading ({ratio:.9f} 1 1)
    hex (3 2 5 4 9 8 11 10)  ({Nr} {Nt} 1) simpleGrading ({ratio:.9f} 1 1)
);

edges
(
{chr(10).join(edges)}
);

boundary
(
    wall       {{ type wall;          faces ((0 6 9 3) (3 9 10 4)); }}
    inlet      {{ type patch;         faces ((1 2 8 7)); }}
    outlet     {{ type patch;         faces ((2 5 11 8)); }}
    symmFront  {{ type symmetryPlane; faces ((0 1 7 6)); }}
    symmRear   {{ type symmetryPlane; faces ((4 5 11 10)); }}
    frontAndBack {{ type empty;       faces ((0 3 2 1) (6 7 8 9) (3 4 5 2) (9 8 11 10)); }}
);
"""
open(f"{case}/system/blockMeshDict", "w").write(bm)

# ---- initial/boundary fields (a = 1 at T = 1, p = 1  ->  U = M)
def field(cls, dim, name, internal, wall, inlet, outlet):
    sym = "        type symmetryPlane;"
    body = lambda s: "    {\n" + s + "\n    }\n"
    return HDR("vol" + cls + "Field", "0", name) + f"""
dimensions      {dim};

internalField   uniform {internal};

boundaryField
{{
    wall
{body(wall)}    inlet
{body(inlet)}    outlet
{body(outlet)}    symmFront
{body(sym)}    symmRear
{body(sym)}    frontAndBack
{body("        type empty;")}}}
"""
zg = "        type zeroGradient;"
open(f"{case}/0/U", "w").write(field("Vector", "[velocity]", "U", f"({M} 0 0)", "        type slip;",
        f"        type fixedValue;\n        value uniform ({M} 0 0);", zg))
open(f"{case}/0/T", "w").write(field("Scalar", "[temperature]", "T", "1", zg, "        type fixedValue;\n        value uniform 1;", zg))
open(f"{case}/0/p", "w").write(field("Scalar", "[pressure]", "p", "1", zg, "        type fixedValue;\n        value uniform 1;", zg))

# ---- controlDict / fvSchemes
open(f"{case}/system/controlDict", "w").write(HDR("dictionary", "system", "controlDict") + f"""
solver          shockFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {endT};
deltaT          1e-5;
writeControl    adjustableRunTime;
writeInterval   {endT / 20:g};
purgeWrite      0;
writeFormat     ascii;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;
adjustTimeStep  yes;
maxCo           {maxCo};
maxDeltaT       1;
""")
def schemes(r, u, t):
    return HDR("dictionary", "system", "fvSchemes") + f"""
fluxScheme      {flux};

ddtSchemes      {{ default Euler; }}
gradSchemes     {{ default Gauss linear; }}
divSchemes      {{ default none; }}
laplacianSchemes {{ default Gauss linear corrected; }}

interpolationSchemes
{{
    default         linear;
    reconstruct(rho) {r};
    reconstruct(U)  {u};
    reconstruct(T)  {t};
}}

snGradSchemes   {{ default corrected; }}
"""
open(f"{case}/system/fvSchemes.upwind", "w").write(schemes("upwind", "upwind", "upwind"))
open(f"{case}/system/fvSchemes.high", "w").write(schemes(lim, lim + "V", lim))
shutil.copy(f"{case}/system/fvSchemes.upwind", f"{case}/system/fvSchemes")
t1 = float(os.environ.get("T_UPWIND", "0.25"))      # flow-through time of the domain is ~ 8/M ~ 1.3
open(f"{case}/Allrun.sh", "w").write(f"""#!/usr/bin/env bash
# stage 1: first-order (upwind) start-up; stage 2: restart with {lim} reconstruction
cd "$(dirname "$0")"
source /opt/OpenFOAM/OpenFOAM-14/etc/bashrc
blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1
cp system/fvSchemes.upwind system/fvSchemes
if [ -n "$INIT_FROM" ]; then
  # finer grid: start from OpenFOAM's own converged coarser solution (avoids the impulsive-start vacuum at the rear wall)
  mapFields "$INIT_FROM" -sourceTime latestTime -mapMethod interpolate > log.mapFields 2>&1 || {{ echo "mapFields failed"; exit 1; }}
else
  # stage 0: very gentle impulsive start (Courant 0.03, first-order)
  foamDictionary -entry endTime -set 0.05 system/controlDict > /dev/null
  foamDictionary -entry maxCo -set 0.03 system/controlDict > /dev/null
  foamDictionary -entry writeInterval -set 0.05 system/controlDict > /dev/null
  foamRun -solver shockFluid > log.run0 2>&1 || {{ echo "stage 0 failed"; exit 1; }}
  foamDictionary -entry startFrom -set latestTime system/controlDict > /dev/null
fi
foamDictionary -entry endTime -set {t1} system/controlDict > /dev/null
foamDictionary -entry maxCo -set 0.2 system/controlDict > /dev/null
foamDictionary -entry writeInterval -set {t1} system/controlDict > /dev/null   # write the start-up result so stage 2 can restart from it
foamRun -solver shockFluid > log.run1 2>&1 || {{ echo "stage 1 failed"; exit 1; }}
cp system/fvSchemes.high system/fvSchemes
foamDictionary -entry startFrom -set latestTime system/controlDict > /dev/null
foamDictionary -entry endTime -set {endT} system/controlDict > /dev/null
foamDictionary -entry maxCo -set {maxCo} system/controlDict > /dev/null
foamDictionary -entry writeInterval -set {endT / 20:g} system/controlDict > /dev/null
NP=${{NPROC:-1}}
if [ "$NP" -gt 1 ]; then
  decomposePar -force > log.decompose 2>&1
  mpirun -np $NP foamRun -solver shockFluid -parallel > log.run2 2>&1 || {{ echo "stage 2 failed"; exit 1; }}
  reconstructPar -newTimes > log.reconstruct 2>&1
else
  foamRun -solver shockFluid > log.run2 2>&1 || {{ echo "stage 2 failed"; exit 1; }}
fi
foamPostProcess -latestTime -func writeCellCentres > log.centres 2>&1
echo done
""")
open(f"{case}/system/mapFieldsDict", "w").write(HDR("dictionary", "system", "mapFieldsDict") + "\npatchMap ();\n\ncuttingPatches ();\n")
NP = int(os.environ.get("NPROC", "1"))
if NP > 1:
    nx = max(d for d in range(1, int(NP**0.5) + 1) if NP % d == 0); ny = NP // nx
    open(f"{case}/system/decomposeParDict", "w").write(HDR("dictionary", "system", "decomposeParDict") + f"""
numberOfSubdomains {NP};
method simple;
simpleCoeffs {{ n ({max(nx, ny)} {min(nx, ny)} 1); }}
""")
os.chmod(f"{case}/Allrun.sh", 0o755)
print(f"case {case}: M={M} {Nt}x{Nr} (half plane) ratio {ratio:.4f} flux {flux} limiter {lim} endTime {endT} maxCo {maxCo}")
