<img src="arts/cover.webp" alt="Cover of Differential-Geometric Analysis of a Captured Bow Shock" width="280">

# Differential-Geometric Analysis of a Captured Bow-Shock
> A Mach 6 Cylinder Study With Two Independent Finite Volume Codes. (proposal T6, minimal version)


## Shock-fitted reference (what the curvature really is)

A captured shock and Billig's correlation disagreed about the stagnation curvature at high Mach number, and neither could say which was wrong. `python-src/shockfit.py` settles it: a small Chebyshev solver in which the bow shock is a boundary of the domain, moved by the exact Rankine-Hugoniot relations, so there is no smeared profile, no localiser and no smoothing length. Three resolutions agree to 2e-5 for M >= 6 and the stagnation pressure is exact to 5e-7.

![Shock-fitted reference against Billig and the captured runs, and the eight-offset ensemble.](figures/png/11_fitted_reference.png)

| M | stand-off: fitted / Billig | kappa0 R: fitted / Billig | captured kappa0 (96x240, l = 0.4 R) |
|---|---|---|---|
| 4 | 0.5429 / 0.5168 | 0.3877 / 0.3276 | 0.380 |
| 6 | 0.4466 / 0.4395 | 0.4429 / 0.4212 | 0.435 |
| 10 | 0.4013 / 0.4045 | 0.4740 / 0.5103 | 0.468 |
| 20 | 0.3829 / 0.3905 | 0.4878 / 0.5920 | 0.486 |

- **The gap is mostly Billig's.** For the inviscid cylinder his curvature is 5% low at M = 6 and 21% high at M = 20; his stand-off is good to 2.5% for M >= 6.
- **Part of it is ours.** The captured curvature is low by up to 10% (M = 7), even in converged runs.
- **Eight grid offsets** (M = 6, 96x240): stand-off scatters by 0.0007, kappa0(0.4 R) runs from 0.392 to 0.438 *smoothly* with the offset, and the mean (0.422) stays 5% below the fitted value. The earlier "0.43 +/- 0.01" was too confident.
- Compact fits for gamma = 1.4, full cylinder, 3 <= M <= 100: stand-off/R = 0.3758 exp(4.688 / M^1.841), Rc/R = 2.019 exp(1.212 / (M-1)^1.475).

Run: `python python-src/shockfit.py 20` (about a minute), `python python-src/shockfit_sweep.py`, `scripts/run_gridmach.sh`, `python python-src/make_figs4.py` (`MODE=color|bw`). Numbers: `results/shockfit_sweep.csv`, `results/gridmach_table.csv`.


## Simulation video

Time-accurate Mach 6 run (HLLE + van Albada): density, Mach number, numerical schlieren, nose zoom and stagnation-line profile, with live histories of stand-off, wall pressure and stagnation curvature against Billig and the exact pitot value. Click a preview for the full 1080p mp4.

[![192x480 simulation preview](videos/video_192_preview.gif)](videos/video_192.mp4)

*192x480 cells, t = 0 to 5 ([mp4](videos/video_192.mp4)). The 96x240 version is [here](videos/video_96.mp4) ([preview](videos/video_96_preview.gif)).*


## Wake-damage video

Time-accurate 96x240 runs of HLLC + van Albada + characteristic reconstruction, with shear-wave diffusion everywhere and sensor-gated (t = 2, t = 20), compared at equal physical time with plain HLLC. The maps show the relative density difference; the graphs show its rms in the wake and in front of the body. The dashed control curve is HLLC compared with itself 0.1 time units earlier, which is the size of difference you get just from the unsteady wake moving.

[![wake damage preview](videos/wake_damage_preview.gif)](videos/wake_damage.mp4)

*Full video: [mp4](videos/wake_damage.mp4); curves: `videos/wake_damage_history.txt`.* Averaged over t = 4 to 5, the wake rms difference to HLLC is 24.3% (shear everywhere), 22.2% (sensor t = 2) and 1.5% (sensor t = 20), against 0.43% for the control. In front of the body all three differ by 2.1-2.3% (control 0.39%). So at this time the wake damage is not a phase effect, and a threshold of 20 avoids it, as in the steady-state map. Caveats: one resolution, one start-up, and a time-accurate wake that keeps moving, so only differences well above the control curve mean anything. A start-up of 600 first-order iterations made all four runs blow up (NaN at about iteration 720); the runs use first order until t = 1.5 instead (`STARTT`, `scripts/run_wakevideo.sh`, `python-src/make_wakevideo.py`).


## Mach-sweep video (M = 4 to 20)

Eleven separate steady-state runs (96x240, HLLE + van Albada, `scripts/run_machsweep.sh`) shown one after another: density with the measured shock and Billig's hyperbola, Mach number, and live graphs of stand-off, stagnation curvature and wall pressure against Billig and the exact pitot value. This is the proposal's T6 range; it is not a transient.

[![Mach sweep preview](videos/mach_sweep_preview.gif)](videos/mach_sweep.mp4)

*Full video: [mp4](videos/mach_sweep.mp4); numbers: `videos/mach_sweep_table.txt`.* Findings, all at 96x240 only:
- **Converged:** M = 4, 6, 7, 10, 12, 20 (residual below 1e-3). **Not converged:** M = 5 (0.08), 8 (1.2), 14 (3.1), 16 (1.1), 18 (6.6e-3). The video marks them with a red ring; their numbers are single snapshots of an unsteady state.
- **Stand-off** is within 2% of Billig for M = 6 to 20 (-0.2% at M = 8, about -1.8% at M = 20) and +5% at M = 4, where Billig's correlation is least reliable.
- **Wall pressure** equals the Rayleigh pitot value to 0.3% in every run except M = 14 (-2.1%, unconverged).
- **Stagnation curvature at l = 0.4 R is 8 to 25% below Billig for M >= 7** (for example 0.486 against 0.592 at M = 20), and 16% above at M = 4. Running the same estimator on Billig's exact curve returns Billig's value, so the gap is not the estimator. The cause was found later with a shock-fitted solution: mostly Billig's correlation, partly a low bias of the captured curvature (see [above](#shock-fitted-reference-what-the-curvature-really-is)).

## Measurement-pipeline video

How the curvature is measured, on the converged 96x240 solution: the density is sampled along the pressure-gradient normal of each ray, an erf is fitted, the erf centre is the shock point; then a smoothing spline joins the points, and the smoothing length l is swept from 0.6 R down to 0.08 R while the curvature profile and kappa0 follow. The trace is checked against `shockloc.localise_all` inside the script.

[![Pipeline preview](videos/pipeline_long_hlle_va_preview.gif)](videos/pipeline_long_hlle_va.mp4)

*Full video: [mp4](videos/pipeline_long_hlle_va.mp4); script `python-src/make_video_pipeline.py`.*

## Noise-floor video

A smooth shock with kappa0 = 0.433 gets random position noise growing from 0 to 0.15 cell heights (300 fixed noise draws scaled by sigma). The histograms of the measured kappa0 for l = 0.1, 0.2 and 0.4 R widen live; the scatter graph marks the noise levels of the HLLE and HLLC runs.

[![Noise floor preview](videos/noise_floor_preview.gif)](videos/noise_floor.mp4)

*Full video: [mp4](videos/noise_floor.mp4); script `python-src/make_video_noise.py`.* Standard deviation of kappa0 at 0.05 h / 0.12 h: 0.15 / 0.30 (l = 0.1 R), 0.031 / 0.074 (0.2 R), 0.0055 / 0.013 (0.4 R); about one draw in five at 0.12 h gives kappa0(0.1 R) <= 0.19. The same numbers as the Monte Carlo table in the paper.


## Start-up transient in slow motion

The first two time units of the impulsive start at 192x480 (HLLE + van Albada, time accurate, 401 snapshots at 0.005 intervals, `scripts/run_startup.sh`). The solver is first order until t = 0.5 (dotted line), then second order. Same panels and live graphs as the first video.

[![Start-up preview](videos/startup_192_preview.gif)](videos/startup_192.mp4)

*Full video: [mp4](videos/startup_192.mp4); curves: `videos/startup_192_history.txt`.* The stand-off (midpoint crossing on the stagnation ray) grows 0.22 -> 0.30 -> 0.38 -> 0.43 at t = 0.25, 0.5, 1.0, 2.0, and the wall pressure falls from about 50 to 46.3 (pitot 46.8). Curvature at l = 0.4 R falls from 0.71 to about 0.42-0.49 over the same time and is still noisy at t = 2; it is not a steady value. The ripples in the post-shock density in the first frames are probably start-up waves travelling between the shock and the wall (not checked).


## Full-plane wake video (does the inviscid wake go asymmetric?)

Time-accurate full-plane run, 384x480 cells (the 192x480 grid over the whole cylinder), HLLE + van Albada, first order until t = 0.6, seeded with a small asymmetric perturbation (1e-3 in v), to t = 12 (about 43 flow-throughs); `scripts/run_fullwake.sh`, `python-src/make_video_fullwake.py`. Panels: density, wake schlieren, a log map of |rho(x,y) - rho(x,-y)|/rho, and live graphs of the wake asymmetry index and the transverse force on the cylinder.

[![Full-plane wake preview](videos/full_wake_preview.gif)](videos/full_wake.mp4)

*Full video: [mp4](videos/full_wake.mp4); curves: `videos/full_wake_history.txt`.* Result: **no sustained asymmetry and no shedding.** The rms wake asymmetry stays below 0.12% for the whole run (mean 0.01% after t = 6) and the transverse force is at most 2e-7 of the drag after t = 1. There is one burst: the asymmetry rises from about 5e-4% at t = 8.5 to 0.11% at t = 10.9 and then decays again. I do not know whether a longer run would grow it, and I did not test other perturbations, resolutions or schemes (HLLC was not run time-accurately on the full plane). This is the inviscid Euler wake of one scheme, so it says nothing about physical shedding.

## Repository layout
All commands are run from the repository root (`.venv/bin/python -I python-src/<script>.py`).

| Path | Contents |
|---|---|
| `c-src/euler2d.c` | C + OpenMP Euler solver (MUSCL, 4 limiters, HLLC/HLLE/Rusanov, SSP-RK2, local dt, characteristic reconstruction, per-direction flux controls, shock sensor). Build: `gcc -O3 -fopenmp c-src/euler2d.c -lm -o bin/euler2d`. `c-src/variants/` holds older source snapshots used for regression checks. |
| `bin/` | Compiled solver binaries (git-ignored; `euler2d_v2`/`v3`/`v4`/`v5`/`v6` are the builds referred to below). |
| `python-src/` | `shockfit.py`, `shockfit_sweep.py` (shock-fitted reference solver); `shockgeom.py`, `shockloc.py`, `measure.py`, `compare_loc.py` (geometry pipeline); `analyze_all.py`, `jitter.py`, `wake.py` (analysis); `make_figs_bw.py`, `make_figs_color.py`, `make_figs2.py`, `make_figs3.py`, `make_figs4.py` (figures). |
| `scripts/` | `run_*.sh` experiment launchers; each `cd`s into `runs/` itself and calls `../../bin/euler2d*`. Outputs go to `runs/<case>/`. |
| `runs/` | One directory per run (`residual.log`, `shockpos.log`, `sol.dat`, ...). Large fields are git-ignored. |
| `results/` | `analysis_table.txt` (`python python-src/analyze_all.py > results/analysis_table.txt`) and `shock_geometry.png`. |
| `notebooks/` | `init_run.ipynb` (executed notebook; `.venv/bin/jupyter lab`). |
| `julia-src/` | `reference.jl` (analytic references), `figures.jl` (CairoMakie figures + independent shock measurement). |
| `paraview/` | `render.py` (`pvpython --force-offscreen-rendering paraview/render.py runs/<case>`). |
| `openfoam/` | OpenFOAM-14 cross-check: case generator, runner, converter, converted fields in `openfoam/sol/`. |
| `figures/` | `bw/` and `color/`: the same figure set in black-and-white and colour (PDF/PNG). |
| `videos/` | Time-accurate simulation videos (`video_96.mp4`, `video_192.mp4`) and the histories plotted in them. |
| `paper/` | LaTeX sources and the built reports `report_color.pdf`, `report_bw.pdf` (`make -C paper`). |

The sections below are a chronological log. They mention scripts and binaries by their bare names (for example `run_freeze.sh`, `euler2d_v2`, `measure.py`); find them in `scripts/`, `bin/`, `python-src/`, `c-src/` respectively. Older entries also refer to `figs/`, which was removed (superseded by `figures/`).

## Results (M=6, Billig: standoff 0.4395, kappa0 0.4212) - current, erf pipeline

![Converged 96x240 solution (HLLE, van Albada), mirrored to the full plane: density and Mach number.](figures/png/01_flowfield_96.png)
*Converged 96x240 solution (HLLE, van Albada), mirrored to the full plane: density and Mach number.*

![Extracted shock position and its deviation from Billig's hyperbola, three grids of each code (OF = OpenFOAM).](figures/png/j5_shock_vs_billig.png)
*Extracted shock position and its deviation from Billig's hyperbola, three grids of each code (OF = OpenFOAM).*

![Measured shock curvature kappa(y) against Billig's analytic profile at smoothing lengths 0.4R and 0.2R.](figures/png/10_kappa_profile_billig.png)
*Measured shock curvature kappa(y) against Billig's analytic profile at smoothing lengths 0.4R and 0.2R.*

![Billig stand-off distance and axis curvature against Mach number (Julia); the filled circle marks M=6.](figures/png/j1_billig.png)
*Billig stand-off distance and axis curvature against Mach number (Julia); the filled circle marks M=6.*

![Normal-shock density and pressure ratios against Mach number.](figures/png/j2_normal_shock.png)
*Normal-shock density and pressure ratios against Mach number.*

Regenerate with `python analyze_all.py [--vtk] > analysis_table.txt` (the script prints the table; it only writes `shock_geometry.png` itself); notebook `init_run.ipynb`.
Reliability flag (final residual): OK < 1e-6, STALL 1e-6..1e-3, UNCONV >= 1e-3. **Only 5 of 35 runs are OK/STALL; 30 are UNCONV and their kappa0 is shown in [brackets] and is not a clean measurement.**

| run | status | standoff | kappa0 at ell = 0.1 / 0.2 / 0.4 R | kappa0 (CV scale, floored 0.1R) |
|---|---|---|---|---|
| 48x120 HLLE+vA (`grid_48`) | OK 3e-10 | 0.4481 (+2.0%) | 0.366 / 0.455 / 0.444 | 0.454 (l=0.27) |
| 96x240 HLLE+vA (`long_hlle_va`) | OK 8e-10 | 0.4474 (+1.8%) | 0.470 / 0.477 / 0.435 | 0.434 (l=0.43) |
| 48x120 HLLE+vL (`hlle_vl_48`) | STALL 6e-5 | 0.4483 (+2.0%) | 0.391 / 0.479 / 0.455 | 0.445 (l=0.51) |
| 48x120 HLLE+vA, char. recon (`char_48`) | STALL 6e-4 | 0.4488 (+2.1%) | 0.364 / 0.463 / 0.442 | 0.452 (l=0.31) |
| 192x480 HLLE+vA (`grid_192`) | UNCONV 0.43 | 0.4468 (+1.7%) | [0.604 / 0.430 / 0.429] | [0.423] |

- Stand-off is 1.7-2.5% above Billig in every run (essentially grid-independent -> Billig's own error, confirmed by the shock-fitted value 0.4466, +1.6%).
- At the larger smoothing lengths kappa0 sits at 0.43-0.48 across grids; below 0.1 R it is estimator-dependent (erf biased high, midpoint low), hence the floor on the automatic scale. The CV-chosen length varies run to run (0.16-0.51 R), so always check the fixed-scale columns too.
- All HLLC runs and most others are UNCONV (limit cycles, see below); `hllc_sb_96` diverged.

## Known limitations
- Half-plane with symmetry on y=0, which suppresses asymmetric carbuncle modes.
- First-order start-up for 1500 iterations, then second order.
- Cause of the 96x240 residual plateau not yet diagnosed (not checked where the residual peaks).
- The captured curvature depends on where the shock sits inside a cell (+/-0.02 at l = 0.4 R, M = 6) and is biased low by about 0.02; whether the solution or the localiser causes the bias is open.
- The shock-fitted solver handles one smooth bow shock on a circular cylinder only (inviscid, gamma = 1.4).

## Residual-plateau diagnosis (96x240, 20000 its; `run_probe.sh`, `runs/probe_*`, `runs/diag_*`)
Residual peaks sit inside the shock front on the flanks (~20 deg for HLLE, ~50 deg for HLLC), not at wall/axis/outer boundary.
Shock radius probed on rays at ~20/45/90 deg (cell ~0.013 in r near the shock), iterations 12000-20000:

| run | final resid | shock osc. std (cells) | drift |
|---|---|---|---|
| HLLE + van Leer | 3.8e-1 | ~0.001 (frozen) | none |
| HLLC + van Leer | 6.0e-1 | up to ~0.1 (p2p ~0.3) | none |
| HLLE + minmod | 3.5e-3 | ~0.001 (frozen) | none |
| HLLC + minmod | 2.3e-1 | ~0.1 (p2p ~0.4) | slow creep, ~+0.008/1e4 its on 45 deg ray |

Conclusions: HLLC shock moves by tenths of a cell (period ~400-4000 its) -> genuine shock-position unsteadiness.
HLLE+van Leer plateaus at 0.38 with a frozen shock position -> residual comes from the shock profile (likely limiter chatter), not motion.
Minmod lowers the plateau by ~100x with HLLE; no run reaches the 1e-10 target at 96x240. Not tested: cause of limiter chatter, 
longer runs, smooth limiter fixes (e.g. freezing the limiter).

## Limiter-freeze test (`run_freeze.sh`, `euler2d.c` arg 9 = freeze iteration; `euler2d_prefreeze.c` = version without it)
Idea: freeze each cell's limiter coefficient phi after iteration N; if limiter switching causes the residual plateau, the residual should fall.
Control (freeze off) reproduces the earlier residual exactly (HLLE+van Leer 3.8e-1 at 20000).

| freeze at | run | outcome |
|---|---|---|
| 12000 | HLLE+vL, HLLC+vL, HLLC+mm | NaN at 12035 / 12073 / 13368 |
| 12000 | HLLE+mm | 9.6e-3 -> 3.5e-1 by 20000 (grows) |
| 14000 (resid 2e-3) | HLLE+mm | 2.2e-3 -> 2.0e-1 by 20000 (grows) |
| 9000 | HLLE+vL | NaN at 9154 |

Result: negative. Freezing makes the residual grow or blows up, even when frozen from the lowest-residual state. Residual is continuous at the freeze point (no jump), so this looks like a real instability of the frozen (linear) scheme, not a freeze-bookkeeping bug.
The limiter-chatter hypothesis is neither confirmed nor ruled out: the frozen scheme is simply not stable enough to test it.
Not tried: freezing only in a band around the shock, bounded/smooth-limiter variants, longer runs, a differentiable limiter, 1e-10 targets with a dissipative start.

## Van Albada comparison (96x240, 20000 its, `runs/probe_*_va`)
Residual at 20000: HLLE: van Leer 3.8e-1 | minmod 3.5e-3 | **van Albada 7.0e-5 (still falling: 1.7e-3 at 16000)**.
HLLC: van Leer 6.0e-1 | minmod 2.3e-1 | van Albada 1.9e-1 (plateau).
HLLE+vA: shock frozen (std ~0.001 cell), stand-off 0.4473, kappa0(ell=0.1,0.2,0.4 R; erf) = 0.470, 0.477, 0.435 (Billig 0.421), shape RMS 0.0059.
HLLC+vA: shock still moves (0.1 cell std, +0.34 cell/1e4 its drift on the 45 deg ray), kappa0 = [0.485, 0.350, 0.397] (erf) -> UNCONV, not a clean measurement.
Reading: for HLLE the plateau depends strongly on limiter smoothness (consistent with limiter chatter, not proven); for HLLC it does not go away, matching genuine shock unsteadiness.

## HLLE + van Albada, 96x240, long run (`runs/long_hlle_va`)
Converged at iteration 50083 (solver criterion: residual < 1e-10 x residual at iteration 1500; absolute ~8e-10 at 50000).
Residual: 7e-5 @20k, 1.3e-6 @30k, 3.7e-8 @40k, 8.3e-10 @50k. Shock position frozen (std 0.000 cells over 40k-60k).
Stand-off 0.4474 (+1.8% vs Billig); kappa0(ell=0.1,0.2,0.4 R; erf) = 0.470, 0.477, 0.435, CV 0.434 (Billig 0.421); shape RMS 0.0059.
First fully converged solution in this study.

## Grid study, HLLE + van Albada, Mach 6 (`run_grid.sh`, `runs/grid_48`, `runs/long_hlle_va`, `runs/grid_192`)

![Density-residual histories: HLLE + van Albada converges on the two coarser grids and stalls on the finest; HLLC and its variants do not converge.](figures/png/07_residual_histories.png)
*Density-residual histories: HLLE + van Albada converges on the two coarser grids and stalls on the finest; HLLC and its variants do not converge.*


| grid | converged | standoff (Billig 0.4395) | kappa0 at ell = 0.1 / 0.2 / 0.4 R (erf; Billig 0.421) | CV kappa0 | shape RMS |
|---|---|---|---|---|---|
| 48x120 | yes (40448 its) | 0.4481 (+2.0%) | 0.366 / 0.455 / 0.444 | 0.454 | 0.0124 |
| 96x240 | yes (50083 its) | 0.4474 (+1.8%) | 0.470 / 0.477 / 0.435 | 0.434 | 0.0059 |
| 192x480 | NO: residual 0.36-0.43 for 120k its (150k cap) | 0.4468 (+1.7%) | [0.604 / 0.430 / 0.429] | [0.423] | 0.0048 |

192x480: shock position frozen (std ~0.003 cell) but residual plateaus; peak is one cell at the stagnation-line shock (i=5, j=161, |res|=73), 9% of sum-sq in i<=2. Treat as unconverged.
Grid convergence of kappa0 (fixed physical ell = 0.4 R): 0.444, 0.435, [0.429]; CV: 0.454, 0.434, [0.423] - consistent with a slow approach to ~0.42-0.43, but the finest point is unconverged and only two points are clean, so NO convergence order is claimed. (An earlier "observed order ~1.6, Richardson limit 0.423" came from the old localiser and is withdrawn.)
Caveats: the 192 point is unconverged; Billig is itself approximate and a large smoothing length flattens the curvature peak.

## 192x480 plateau investigation (HLLE+van Albada; `run_plateau.sh`, `runs/p192_*`, `PROBE_I/PROBE_J` env vars log a cell to probecell.log)
- Residual peak (|res|~73) is one cell on the stagnation-line shock (i=5, j=161) where the ~1-cell-thick shock steps from radial row 160 to 161. Cell density there is ~1.27.
- Time probe (delta=0, 20k-40k its): rho in cell (5,161) oscillates, ptp 0.46 -> 0.53 (bounded-to-slightly-growing), dominant period ~400-600 its. Neighbour (5,160) ptp 0.17 -> 0.22. A local limit cycle, not a frozen profile.
- Grid-offset test at 192x480: delta=0 resid 0.36 (40k); delta=0.25 resid 0.23 (60k); delta=0.5 resid 1.2 (60k). None converge; shock-cell ptp ~0.06 (0.25) / ~0.10 (0.5). Hypothesis "sub-cell shock position cures the plateau" is rejected: offset changes amplitude, not existence (0.5 is worse).
- Unexplained: why 96x240 converges but 192x480 does not. Untested: CFL (fixed 0.4, local time stepping), first-order start-up length, a more dissipative flux near the stagnation line, odd-even decoupling at the grid-aligned shock.

## CFL test at 192x480 (CFL env var; `runs/cfl02_192`, CFL 0.2, delta 0, 80000 its)
Residual: 4.6 @10k, 8.6e-1 @20k, 2.5e-1 @30k, 5.4e-2 @40k, 1.0e-1 @50k, 2.6e-1 @60k, 3.7e-1 @70k, 4.8e-1 @80k (not converged).
Probe cell (5,161) rho: mean 1.30, ptp 0.52-0.53 at 60k-80k (CFL 0.4: mean 1.305, ptp 0.534). Oscillation period ~240 its (CFL 0.4: ~400-600).
Same onset (at ~2x the iterations = same pseudo-time), same mean and amplitude; period scales with dt. => not a time-step/CFL effect; a property of the spatial discretisation at the stagnation-line shock.

## Remaining-candidate tests (solver `euler2d_v2`, built from `euler2d.c`; env switches RECON=char|cons, STARTUP=n, HYB=thr, SYMFO=n, FULL=1, PERT=eps, CFL=x; scripts `run_variants1.sh`, `run_variants2.sh`)
Regression: default settings reproduce the earlier 48x120 run exactly (resid 3.8979e-4 @8000). Full-plane (FULL=1, same spacing) reproduces the half-plane residual to 7 digits at 48 and 192.
Baseline 192x480 (HLLE+van Albada, delta 0, CFL 0.4): resid 5.3e-2 @20k, 0.34 @30k, 0.36 @40k, 0.37 @50k; probe cell (5,161) range 0.53.

| test (192x480, 50k its) | residual 30k/40k/50k | probe (5,161) | verdict |
|---|---|---|---|
| start-up 8000 its first order | 0.29/0.42/0.35 | identical limit cycle (range 0.534) | no effect |
| hybrid Rusanov at shock-flagged cells (thr 3) | 0.93/0.83/0.74 | frozen | worse (48x120: thr 0.3 -> 1.3, thr 3 -> 0.17, Rusanov everywhere -> 1.1, vs 4e-4 baseline) |
| conserved-variable reconstruction | NaN at iter ~1505 (also NaN at 48x120, even with 6000-its start-up) | - | unusable here |
| characteristic reconstruction | 8.9e-2/1.6e-2/5.5e-2 (48x120: plateau 6e-4 vs 1e-10 baseline) | frozen | lower but fluctuating, not converged |
| first-order faces next to symmetry planes, n=2/4/8 | n=2: 3.6e-2/2.9e-2/1.3e-1; n=4: 2.1e-1/3.2e-2/1.8e-2; n=8: 6e-3 flat | frozen | residual drops but the solution moves (stand-off 0.4482/0.4496/0.4507 vs 0.4468; kappa0 degraded at n=8) - diagnostic, not a fix |
| full plane (no symmetry plane), PERT=1e-3 | identical to baseline: 0.34/0.36/0.37 | identical (range 0.534) | plateau is NOT caused by the symmetry boundary |

Odd-even diagnostic (post-shock p, rho, alternating component along the shock): p ~3e-4 relative in both the converged 96x240 and plateaued 192x480 runs; rho 3.3e-4 vs 1.0e-3. No clear link.
Characteristic and first-order variants leave a smaller residual near the wake-side axis (rays 184-187) once the front-shock limit cycle is suppressed.
Not established: the root cause. What is known: it is a bounded limit cycle at the grid-aligned stagnation-line shock (one-cell profile), independent of CFL, start-up, symmetry plane; its amplitude depends on the sub-cell shock position (offset, SYMFO change it); extra dissipation worsens it.
Note: the old localiser gave kappa0 = 0.00 / 0.70 at 192x480 (one-cell-shock noise); the erf pipeline below removes this. Variant-test kappa0 values quoted in this section were from the old localiser - use `analysis_table.txt`.

## Erf-fit shock localisation (`shockloc.py`, `compare_loc.py`)
Per the proposal's Stage 2: coarse per-ray guess -> normal from interpolated -grad p -> sample rho at 13 points over +-6 cells -> erf fit (free rho1, rho2, xi*, w). `mid` (midpoint crossing) and `grad` (old radial gradient peak) kept for comparison. Only rays with a resolved bow shock (r < 0.8 rmax, density jump > 1.5, theta < 100 deg) are used; the old pipeline also fed wake rays to the spline.
Smoothing is now in PHYSICAL units (ell in units of R) so grids compare like for like; GCV (scipy default; later superseded by floored CV in measure.py, see "Caveat fixes") as the proposal's default scale.

| run | estimator | scatter/h | kappa0 at ell = 0.05 / 0.10 / 0.20 / 0.40 | GCV kappa0 |
|---|---|---|---|---|
| 48x120 | grad / mid / erf | 0.127 / 0.067 / 0.066 | erf 0.308 0.366 0.455 0.444 | grad 0.495, mid 0.405, erf 0.455 |
| 96x240 | grad / mid / erf | 0.415 / 0.089 / 0.103 | erf 0.464 0.470 0.477 0.435 | grad 0.434, mid 0.406, erf 0.432 |
| 192x480 (plateau) | grad / mid / erf | 0.520 / 0.106 / 0.115 | erf 0.532 0.604 0.430 0.429 | grad 0.746, mid 0.439, erf 0.428 |
| 192x480 char recon | grad / mid / erf | 0.543 / 0.119 / 0.103 | erf 0.592 0.630 0.464 0.429 | grad 0.431, mid 0.428, erf 0.644 |
| 192x480 symfo8 | grad / mid / erf | 0.515 / 0.101 / 0.106 | erf 0.541 0.591 0.575 0.505 | grad 0.739, mid 0.384, erf 0.538 |

Billig kappa0 = 0.4212. Erf fit: median shock width w/h = 0.86 / 1.02 / 1.06 (48/96/192), fit sigma_xi/h ~0.08-0.10.

Findings: both normal-based estimators cut point scatter ~4-5x on the finer grids (0.1 h vs 0.4-0.5 h) and remove the pathological 192x480 values (0.70, 0.00). Erf is NOT better than the simple midpoint on scatter. kappa0 still depends on the smoothing length: erf is biased high and midpoint low for ell <= 0.1 R; for ell >= 0.2 R values sit 0.43-0.48. GCV-erf kappa0 on the 48/96/192 baselines = 0.455, 0.432, 0.428 (192 not converged; GCV picked a too-small scale on the char run -> 0.644, so GCV alone is not safe).

## Pipeline switched to erf localisation
`analyze_all.py` (writes `analysis_table.txt`, `shock_geometry.png`; `--vtk` for ParaView files) and `init_run.ipynb` now use `measure.py` -> `shockloc.py` (erf fit along the normal), physical smoothing lengths ell = 0.1/0.2/0.4 R plus GCV. Full-plane runs are measured on the upper half only.
All kappa0 values quoted ABOVE this section from the earlier grid study / variant tests used the old radial-gradient localiser (cell-unit smoothing); use `analysis_table.txt` for the current numbers. Standoff is essentially unchanged by the switch.

## Caveat fixes (erf-pipeline follow-up)
- **Stale numbers:** kappa0 values in the results, van Albada, long-run and grid-study sections replaced with erf-pipeline values; the old Richardson claim withdrawn (see above).
- **Unreliable runs:** `analyze_all.py` now flags every run OK / STALL / UNCONV from its final residual, brackets UNCONV kappa0 in the table and leaves those runs out of `shock_geometry.png`.
- **Automatic scale:** scipy-GCV (which chose too small a scale, 0.644 on `v_char`) replaced by 5-fold cross-validation over ell in [0.1, 0.6] R, with mirror copies held out together; the chosen ell is reported. `v_char` now gives [0.502] (ell 0.16); the chosen ell still varies 0.16-0.51 R, so fixed-scale columns remain the primary evidence.
- **Wake/outer-ray exclusion:** the cutoffs (theta <= 100 deg, r <= 0.8 rmax, jump >= 1.5) are now parameters. Sensitivity on the converged 96x240 run: at fixed ell the stagnation kappa0 is unchanged to ~1e-5 for theta cutoffs 60-120 deg, r cutoffs 0.6-0.95 rmax and jump >= 3 (ell = 0.1/0.2/0.4: 0.4702 / 0.4770 / 0.4350). It only moves once the cutoff reaches y < ~0.7 (theta <= 30 deg: ell 0.4 -> 0.4365; theta <= 15 deg: 0.452). The CV-chosen scale does shift with the cutoff (0.27-0.43 R).
- **Visuals:** `.vtk` files regenerated for all runs (`analyze_all.py --vtk`); ParaView images (white background, black labels) regenerated for `grid_48`, `long_hlle_va`, `grid_192` (`runs/<case>/density.png`, `mach.png`). Images for other cases are not regenerated.

## HLLC + characteristic reconstruction (`run_hllc_char.sh`; van Albada; `runs/hc_*`; env RECON=char)

| run | residual | shock-position std on probe rays 20/45/90 deg (cells) | where the residual sits | kappa0 ell=0.1/0.2/0.4 R [UNCONV] |
|---|---|---|---|---|
| 48x120 prim (control) | 1.1e-1 | 0.08 / 0.11 / 0.06 | 74% within 3 cells of the shock, flank 28-43 deg | [0.537 / 0.557 / 0.417] |
| 48x120 char | 1.4e-1 | 0.06 / 0.11 / 0.14 | 20% near shock, spread | [0.583 / 0.584 / 0.434] |
| 96x240 prim (20k its, `probe_hllc_va`) | 1.9e-1 | 0.003 / 0.10 / 0.03 | shock flank | [0.485 / 0.350 / 0.397] |
| 96x240 char | 1.2e-1 | 0.00 / 0.075 / 0.006 | 37% near shock, ~48 deg flank | [0.615 / 0.505 / 0.439] |
| 192x480 char (60k its) | 2.3e-1 | 0.00 / 0.00 / 0.00 | rear of the cylinder (theta ~157 deg, r=1.18), 0% near the front shock | [0.181 / 0.333 / 0.425] |

Result: HLLC+char does NOT converge at any grid (residual 0.1-0.3 throughout; HLLE+vA converges on 48 and 96). Characteristic reconstruction does freeze the front shock at 96-192 (std ~0 on most probe rays) and cuts point scatter (0.094 vs 0.22 h at 48x120; 0.146 vs 0.197 at 96x240), but the unsteadiness moves elsewhere: the 45 deg flank at 96x240, the rear/wake region at 192x480. At 192x480 the front shock is steady while the global residual is not, so front-shock quantities there may be usable, but kappa0 at ell <= 0.2 R is poor (0.18, 0.33 vs 0.43-0.48 for converged HLLE) and I have not diagnosed why. The rear-flow unsteadiness could be physical (HLLC is less dissipative on shear layers, and the symmetry plane may mask asymmetric shedding) or numerical; not tested.

## HLLC + characteristic reconstruction on the FULL plane (`run_hllc_full.sh`, `runs/hcf_*`; FULL=1, PERT = seed amplitude)

| run | residual (last) | mirror asymmetry of the final field (upper vs mirrored lower half) | residual location |
|---|---|---|---|
| 96x240 half-plane (`hc_char_96`) | 1.2e-1 | - | ~48 deg flank |
| 96x240 full, no seed | 1.2e-1, history IDENTICAL to the half-plane run | max drho 6e-5, max dv 5e-5 (round-off) | flank, symmetric pair at 48 / 312 deg |
| 96x240 full, seed 1e-3 | 1.3e-1 | max drho 4.7e-2 (at the 48 deg flank), rms 7.8e-4 | flank |
| 192x480 half-plane (`hc_char_192`) | 2.3e-1 | - | rear, theta ~157 deg, r 1.18 |
| 192x480 full, seed 1e-3 | 3.0e-1 | **max drho 0.32, max dv 3.7 at theta 176 deg, r 2.26 (wake); rms drho 1.1e-2** | rear, theta ~159 deg, r 1.16 (40% of sum-sq in the rear angular bands) |

Findings: (1) the 96x240 flank unsteadiness is symmetric and not a symmetry-plane artefact (unseeded full plane reproduces the half plane to round-off). (2) At 192x480 the rear flow is genuinely unsteady, and with the symmetry plane removed (seeded) a large asymmetric wake develops: the rear-flow residual there is a flow instability, not a boundary artefact. (3) The front shock is unaffected: upper-half kappa0 on the full-plane runs equals the half-plane values to 3 decimals ([0.181 0.333 0.425] at 192, [0.615 0.505 0.439] at 96), and front-shock radius differs between upper and lower half by less than one cell (measure is cell-quantised). So the odd low kappa0 at 192x480 (ell <= 0.2 R) is NOT caused by wake asymmetry; its cause is still undiagnosed.
Not tested: unseeded 192x480 full plane (whether round-off alone triggers the asymmetry), other seed amplitudes, longer runs (does the wake reach a periodic state?), HLLE on the full plane at 192x480 (the converged-flux wake).

## OpenFOAM-14 cross-check (`openfoam/`; independent code, different scheme family)

![Curvature profile kappa(y) at l=0.4R, in-house solver (solid) against OpenFOAM (dashed), three grids; dotted line is Billig.](figures/png/05_openfoam_vs_mine.png)
*Curvature profile kappa(y) at l=0.4R, in-house solver (solid) against OpenFOAM (dashed), three grids; dotted line is Billig.*

![Density along the stagnation line for both codes and all grids; the curves overlay to line width.](figures/png/j6_stagnation_line.png)
*Density along the stagnation line for both codes and all grids; the curves overlay to line width.*

OpenFOAM 14 `foamRun -solver shockFluid` (Kurganov central flux, inviscid, gamma 1.4, perfect gas), same half-annulus geometry and radial stretching as `euler2d.c`, symmetry planes at theta = 0/pi, slip wall, freestream outer arc for theta < 90 deg, zero-gradient outflow for theta > 90 deg. Files: `make_case.py` (case generator), `run_of.sh` (`./run_of.sh tag Nt_half Nr NPROC [INIT_FROM case]`), `to_sol.py` (converts the OpenFOAM fields to the `sol.dat` format so `measure.py` applies unchanged), cases in `openfoam/cases/of48|of96|of192`. Start environment: `source /etc/profile.d/openfoam-14.sh; unsetopt NOMATCH; ofoam` (or just run `source /opt/OpenFOAM/OpenFOAM-14/etc/bashrc` in bash). View in ParaView: `cd openfoam/cases/of96 && touch of96.foam && paraview of96.foam`.

Deviations from my solver, forced by the solver's behaviour (not chosen for convenience):
- **Minmod, not van Albada.** With van Leer or van Albada reconstruction `shockFluid` crashes (negative temperature) at t~0.4 at any Courant number tried (0.1, 0.2): a near-vacuum forms in the rear wake (p ~ 1e-31 at the rear stagnation point). Minmod is stable. So the comparison is not limiter-matched.
- **Start-up.** Impulsive start works at 48x120 (upwind start-up to t=0.25, then minmod) but at 96x240 the rear-wall vacuum kills it even at Courant 0.03 (negative internal energy at t=0.034). 96x240 and 192x480 are therefore initialised by `mapFields` from OpenFOAM's OWN coarser solution (48 -> 96 -> 192); no data from my solver is used.
- Runs to t = 20 (~15 flow-throughs); reconstruction variables are (rho, U, T), mine are primitives (rho, u, v, p); cell centres are volume centroids (mine: vertex averages).

| grid | code | stand-off (Billig 0.4395) | kappa0 at ell = 0.1 / 0.2 / 0.4 R | CV kappa0 (ell) | scatter/h | shape RMS |
|---|---|---|---|---|---|---|
| 48x120 | OpenFOAM KT/minmod | 0.4489 (+2.2%) | 0.569 / 0.514 / 0.450 | 0.480 (0.27) | 0.042 | 0.0100 |
| 48x120 | euler2d HLLE+vA (OK) | 0.4481 (+2.0%) | 0.366 / 0.455 / 0.444 | 0.454 (0.27) | 0.066 | 0.0124 |
| 96x240 | OpenFOAM KT/minmod | 0.4480 (+1.9%) | 0.527 / 0.429 / 0.429 | 0.430 (0.43) | 0.072 | 0.0061 |
| 96x240 | euler2d HLLE+vA (OK) | 0.4474 (+1.8%) | 0.470 / 0.477 / 0.435 | 0.434 (0.43) | 0.103 | 0.0059 |
| 192x480 | OpenFOAM KT/minmod | 0.4474 (+1.8%) | 0.365 / 0.410 / 0.432 | 0.433 (0.43) | 0.147 | 0.0052 |
| 192x480 | euler2d HLLE+vA (UNCONV) | 0.4468 (+1.7%) | [0.604 / 0.430 / 0.429] | [0.423 (0.27)] | 0.115 | 0.0048 |

Findings: (1) Stand-off agrees between the two independent codes to <= 0.0008 R (0.2%) on every grid and sits +1.7-2.2% above Billig in both, which supports reading that gap as Billig's own error. (2) kappa0 at ell = 0.4 R agrees to <= 0.006 (OpenFOAM 0.450 / 0.429 / 0.432 vs 0.444 / 0.435 / 0.429), and the CV values agree to 0.026 (48), 0.004 (96), 0.010 (192); both approach ~0.43 versus Billig's 0.421. (3) At ell <= 0.2 R the two codes differ by up to 0.2 (e.g. 0.569 vs 0.366 at ell = 0.1, 48x120): fine-scale curvature depends on the scheme and the estimator, so only the ell >= 0.4 R values are cross-validated. (4) OpenFOAM's front shock is steady (identical stand-off and kappa0 at t = 10..20 on 48x120), but the global density field still drifts (relative L2 change per unit time 2e-4 / 1.4e-3 / 4.5e-4 at 48/96/192), most likely the wake, so it is not fully converged either; its 192x480 solution did NOT show the limit cycle that stops my HLLE solver converging there, although it was initialised from the 96x240 solution and uses a different (more dissipative) scheme.
Not done: matching the limiter (van Albada) in OpenFOAM, a grid-convergence order from the OpenFOAM series (stand-off differences 0.0009, 0.0006 -> too few points), full-plane OpenFOAM runs.

## HLLE + van Albada, full plane, 192x480 (`run_hlle_full.sh`, `runs/hef_192_*`)
Residual history identical (to the digit) with and without the symmetry plane and with and without the asymmetric seed (0.34 / 0.36 / 0.37 at 30k/40k/50k): the front-shock limit cycle is intrinsic, not a symmetry-plane or wake effect; largest residual is a symmetric pair at +-26 deg. Unseeded run stays mirror-symmetric to round-off (max drho 3e-9). Seeded run grows an asymmetric wake (max drho 0.137, max dv 3.1 at theta ~177 deg; rms drho 3.7e-3 vs 1.1e-2 for HLLC+char) with the front shock unchanged (upper-half kappa0 at ell = 0.1/0.2/0.4 R: 0.598 / 0.460 / 0.432, CV 0.439, same in both runs).

## Diagnosis: low kappa0 (0.181 / 0.333) for HLLC + char at 192x480 (`hc_char_192`, `hcf_192_seed`)

![Stagnation curvature against smoothing length for the 192x480 variants and OpenFOAM; dotted line is Billig.](figures/png/06_kappa0_scale_space_192.png)
*Stagnation curvature against smoothing length for the 192x480 variants and OpenFOAM; dotted line is Billig.*

![Monte Carlo distribution of the stagnation curvature on a smooth curve (true kappa0 = 0.433) for shock-position noise of 0.12h and 0.05h.](figures/png/09_montecarlo.png)
*Monte Carlo distribution of the stagnation curvature on a smooth curve (true kappa0 = 0.433) for shock-position noise of 0.12h and 0.05h.*

Not a shock-shape difference. Findings:
- Stand-off (0.4476) and the shape error against Billig (-0.008 R, same offset as `grid_192`/`v_char`) are normal; the near-axis points of `hc_char_192` differ from `grid_192` by only 0.0004-0.0007 R (0.1-0.2 cell, h = 0.0038 R) on average.
- One localised point at y = 0.083 is displaced by 0.0019 R (~0.5 cell) from its neighbours (the residual of the near-axis points about a quartic is 0.00044 R rms otherwise). A smoothing length of 0.1 R spans only ~8 points, so this one point drives kappa0(0.1).
- Dropping that single point gives kappa0(0.1) = 0.434 (was 0.181). The midpoint localiser gives 0.452 on the same solution. A plain parabola fit over |y| < 0.3 / 0.5 / 0.7 gives 0.474 / 0.437 / 0.433 (erf) and 0.437 / 0.430 / 0.437 (mid). kappa0(0.4) = 0.425 was never affected.
- `grid_192` shows the same estimator sensitivity in the other direction (erf 0.604, mid 0.361 at ell = 0.1), so this is the known ell <= 0.1 R noise floor of the localisers, not something specific to HLLC. The run is unconverged (residual 0.23), so the shock sits in a time-varying one-cell layer and the outlier is consistent with that.
Conclusion: quote kappa0 for this run only at ell = 0.4 R (0.425; parabola fit 0.43 +- 0.01). The ell = 0.1 R (0.181) and ell = 0.2 R (0.333) values are both contaminated by the outlier, and the cross-validated value (0.390 at ell = 0.27) is partly affected too. (The point is 0.0019 R from its neighbours and 0.0026 R from the HLLE run's shock at the same y.) Not done: identifying which snapshot-level mechanism produced the y = 0.083 outlier, or a robust (outlier-resistant) spline in `measure.py`.

### Outlier-resistant spline (`measure.kappa0_robust`, outputs `k0r_*`, `nd_*`)
`measure()` now also returns kappa0 from an iteratively reweighted (Tukey bisquare) version of the same smoothing spline (`k0r_0.10/0.20/0.40`, and `nd_*` = number of points downweighted below 0.5). The weight of a point falls to ~0 when its distance from the current fit exceeds c x the LOCAL median distance (+-12 points), c = 4. The default columns (`k0_*`, CV, `analysis_table.txt`) are unchanged, so earlier numbers do not move.
- Tried first and rejected: a Hampel point filter (local-quadratic predictor, 4-5 sigma). It removed noisy flank points (y > 2.4) and still missed the y = 0.083 point, because a one-cell outlier is only ~4-5x the local noise (0.0004 R rms) and quadratic extrapolation from neighbours at this spacing is itself noisy.
- Result of c = 4 on `hc_char_192`: kappa0 at ell = 0.1 / 0.2 / 0.4 R goes 0.181 / 0.333 / 0.425 -> 0.444 / 0.444 / 0.427, i.e. the diagnosed outlier is repaired and the three scales agree.
- Cost: the reweighting is not selective enough. It downweights 17-36 of ~107 points per scale and moves clean runs at ell <= 0.2 R: `hc_char_48` ell = 0.2 R 0.584 -> 0.403, `grid_48` 0.455 -> 0.502 (c = 4 sweep), `grid_192` 0.430 -> 0.475, `long_hlle_va` 0.477 -> 0.430. At c = 6-8 the clean runs barely move (<= 0.03) but `hc_char_192` only reaches 0.21-0.29 at ell = 0.1 R. c = 10 does nothing.
Conclusion: no single threshold both repairs the one-cell outlier and leaves normal noise alone, so `k0r_*` is a diagnostic to compare against `k0_*` (a large difference flags a contaminated fit), not a replacement. The ell = 0.4 R value is the same either way (0.425 vs 0.427). Not done: a CV-chosen c, or fixing the cause in the localiser (why the erf fit misplaces one ray by half a cell).

### Why the erf fit "misplaces" one ray (`hc_char_192`, rays 3 and 11, y = 0.083 and 0.273): it does not
The localiser is not at fault; the field itself has a ~0.2-0.3 h position error on those rays, from HLLC's ray-to-ray jitter in the post-shock state.
1. **All localisers agree.** On rays 2/3/4 the offsets along the normal are erf -0.77/-0.19/-0.56 h, midpoint -0.66/-0.27/-0.52 h, mass-conserving -0.74/-0.23/-0.53 h. Ray 3 (and ray 11) sit ~0.5 h further out than their neighbours in every estimator (the smooth trend accounts for ~0.2 h of that, leaving ~0.3 h).
2. **Not the sampling normal.** The pressure-gradient normal is tilted up to 7 deg from the grid ray (cells are ~6 h wide tangentially, so a tilted line could mix neighbouring rays). Forcing the normal to be radial (`localise_all(..., normal="radial")`, new option, default unchanged) changes kappa0 by <= 0.003 and the near-axis scatter by <= 0.001 h: hypothesis refuted.
3. **Not unsteadiness.** In `hc_char_192` the density residual at the front-shock cells is 0.000 on every ray (the plateau residual sits in the rear wake). The odd profile is a steady feature. (In the unconverged HLLE `grid_192` the front-shock cells do carry residual, up to 72 at ray 5.)
4. **The raw cells are different on those rays.** Ray 2: ... 5.37 | 4.27 1.05 | 1.00 (one transition cell). Ray 3: ... 5.05 | 4.98 2.34 | 1.00 (shock smeared over two cells, post-shock plateau 5.1 instead of 5.4). The post-shock plateau jitters from ray to ray: 5.30 5.29 5.38 **5.11** 5.45 5.18 5.27 5.29 5.40 ... (rms 1.35% of the mean over the 38 front rays with |y| < 0.9, vs 0.61% for HLLE `grid_192`, 0.38% for converged `long_hlle_va`, 0.33% `grid_48`; HLLC runs 1.0-1.35% at all three grids). The ray-to-ray position error of the shock (mass-conserving estimator, 0.085 h rms vs 0.03-0.05 h for HLLE) is anticorrelated with this plateau jitter: r = -0.88 (hc_char_192), -0.88 (96), -0.95 (48); weaker for HLLE (-0.19..-0.52, +0.34 at 48). This is consistent with the known odd-even/transverse noise of HLLC behind a grid-aligned shock (same family as Quirk's decoupling); I have not isolated the HLLC term responsible, so "consistent with" is as far as this goes.
5. **That noise is enough to give 0.18.** Monte Carlo (1500 draws of white noise on the smooth Billig-like curve through the same sample positions; true kappa0 = 0.433 at every scale): with the measured near-axis scatter of this run (0.12 h) kappa0 at ell = 0.1 / 0.2 / 0.4 R is 0.47 +- 0.28 / 0.435 +- 0.07 / 0.433 +- 0.012 (5-95%: [0.05, 0.95] / [0.32, 0.55] / [0.41, 0.45]); P(kappa0(0.1) <= 0.19) = 20%. At HLLE-level noise (0.05 h): 0.44 +- 0.15 at ell = 0.1 R, P = 4%. So the measured 0.181 / 0.333 are ~1 sigma and ~1.5 sigma low draws, and the measured 0.425 at ell = 0.4 R is within 1 sigma of 0.433.
Conclusion: kappa0 at ell = 0.1 R has a noise floor of +-0.15 to +-0.3 at 192x480 for ANY estimator, 2x worse for HLLC than HLLE, and 0.4 R (+-0.01) is the only smoothing length where the front-shock curvature is resolved above that noise. Only the HLLC jitter amplitude is a solver property; its sign on any given ray (hence 0.18 here, not 0.7) is chance. Not done: tracing the jitter to a specific HLLC flux term (e.g. an HLLC-to-HLLE switch near the shock) and confirming it vanishes.

### Tracing the HLLC jitter to a flux term (`euler2d_v3`, `run_trace.sh`, `run_trace2.sh`, `jitter.py`)

![Near-axis shock-position jitter in cell heights for the flux variants at 96x240 and 192x480.](figures/png/08_jitter_summary.png)
*Near-axis shock-position jitter in cell heights for the flux variants at 96x240 and 192x480.*

![Post-shock density near the axis at 192x480: HLLC, shear-diffused HLLC, sensor-gated variant, HLLE.](figures/png/02_shock_zoom_192.png)
*Post-shock density near the axis at 192x480: HLLC, shear-diffused HLLC, sensor-gated variant, HLLE.*

`euler2d.c` (build `gcc -O3 -fopenmp euler2d.c -lm -o euler2d_v3`; with no new env vars it reproduces `euler2d_v2` exactly: residual 2.156033 after 3000 its at 96x240, and `tr192_hllc` reproduces `hc_char_192` to the printed digits) now takes per-face-direction switches: `FLUXI/FLUXJ` (flux kind on i-faces = between rays, theta direction; j-faces = radial), `EPSI/EPSJ` (consistent blend F = F_HLLE + eps (F_HLLC - F_HLLE)), `SHEARI/SHEARJ` (star states carry the tangential velocity of the HLL average state instead of each side's own, kinetic energy adjusted consistently; this removes the resolved shear wave and keeps the contact for rho, p), and `MASKI/MASKJ` (swap single flux components to HLLE). Metric (`jitter.py`): rms ray-to-ray deviation of the post-shock plateau density (%) and of the mass-conserving shock position (cell units h) about a smooth cubic in y^2. 96x240 / 192x480, HLLC + van Albada + char recon, 30000 / 40000 its.

Near the axis (|y| < 0.9), where the jitter that matters for kappa0 lives:

| run | 96x240 plateau / position | 192x480 plateau / position |
|---|---|---|
| HLLC (baseline) | 1.09% / 0.070 h | 1.35% / 0.084 h |
| HLLE (reference; 192: unconverged `grid_192`) | 0.32% / 0.028 h | 0.61% / 0.049 h |
| shear diffused, radial faces only (`SHEARJ`) | 1.16% / 0.078 h | 1.21% / 0.077 h |
| shear diffused, both directions (`SHEARI SHEARJ`) | 0.90% / 0.032 h | 0.96% / 0.048 h |
| 25% HLLE blend, radial only (`EPSJ=.25`) | 1.13% / 0.078 h | not run |
| 25% HLLE blend, both (`EPSI EPSJ=.25`) | 0.43% / 0.030 h | not run |

Findings:
1. **Normal-momentum flux is not the cause**: swapping it to HLLE changes nothing (plateau 2.65-2.75% vs 2.74%, |y| < 1.5 window). Swapping mass or energy flux alone, or tangential momentum on radial faces, is not a valid test: the scheme blows up (NaN within 200 iterations) because the mixed fluxes are inconsistent with each other.
2. **The responsible term is the HLLC shear-wave (tangential-velocity) restoration in the star states, needed on BOTH face directions to matter**: replacing it on both sets of faces brings the near-axis position jitter to the HLLE level (0.084 -> 0.048 h at 192x480; 0.070 -> 0.032 h at 96x240); on either set alone it does nothing near the axis (0.077-0.078 h). Further evidence that the culprit is "zero dissipation on the shear/contact wave" and not a specific number: only a 25% admixture of HLLE on both directions already gets 0.030 h, while the same admixture on radial faces alone does nothing (0.078 h). (In the wider |y| < 1.5 window radial faces alone give about half the plateau reduction, 2.74 -> 1.44%, because the flank shock is oblique and its normal is not radial.)
3. **Physical reading**: a grid-aligned one-cell shock gives HLLC a tangential-velocity jump that the exact-contact/shear logic transports with zero numerical dissipation, so noise in the tangential velocity of neighbouring rays is not damped and shows up in the post-shock state; adding any shear diffusion damps it. This is the standard odd-even/carbuncle mechanism, here shown to be the only HLLC-vs-HLLE difference that matters for this metric.
4. **What it does to the measurement**: the fit scatter reported by `measure` drops 0.160 -> 0.117 h (192x480) and 0.135 -> 0.094 h (96x240) with both-direction shear diffusion (HLLE: 0.077 h at 96). kappa0(ell = 0.4 R) is unchanged (0.425-0.450 for all variants). kappa0(0.1 R) moves around (192x480: HLLC 0.181, shJ 0.604, shIJ 0.628; 96x240: HLLC 0.615, shJ 0.178, shIJ 0.461, HLLE 0.462), exactly as the noise floor (+-0.15 to +-0.3) predicts, so it cannot be used to judge the fix.
Caveats: two grids and one metric (not 48x120); the shear-diffused variants are still not converged at 192x480 (residual 1.9e-2 vs 5.7e-2 baseline after 40000 its, 3.6e-3 vs 0.18 at 96x240); diffusing the shear wave everywhere in the domain also smears the wake shear layer, which I did not examine; the near-axis position jitter has only 19 / 38 rays, so differences of ~0.01 h are noise.

#### 48x120 result for the shear-diffused variants (`tr48_*`, 60000 its, same settings)
Near axis (|y| < 0.9, only 9 rays): position jitter HLLC 0.067 h, HLLE 0.012, shear radial-only 0.066, shear both directions 0.026, 25% HLLE blend both 0.034: same ordering as at 96x240 and 192x480 (radial-only does nothing, both directions gets most of the way to HLLE). But the support is weaker than on the finer grids: (a) the plateau jitter does NOT fall (HLLC 1.05%, shear both 0.98%, HLLE 0.19%, blend 0.51%), (b) in the wider window |y| < 1.5 (15 rays) the shear-diffused runs are no better and the plateau jitter is worse (HLLC 1.69%, shear both 2.39%, blend 2.19%, HLLE 0.65%; position 0.071 / 0.090 / 0.092 / 0.074 h). With 9-15 rays and differences of 0.01-0.03 h I would not call the 48x120 grid confirmation; it is at best consistent. Fit scatter from `measure`: HLLC 0.109 h, shear both 0.079, blend 0.079, HLLE 0.044. kappa0: HLLC 0.234 / 0.442 / 0.436, HLLE 0.364 / 0.463 / 0.442, shear-both 0.450 / 0.490 / 0.422 (ell = 0.1 / 0.2 / 0.4 R); the ell = 0.4 R values agree to 0.02, ell = 0.1 R scatters between 0.16 and 0.65 as expected. Residuals after 60000 its: HLLC 0.18, blend 0.15, shear-both 3.4e-2, shear-radial 6.4e-4, HLLE 6.1e-4 (only the last two are near converged).
Updated conclusion on the shear-wave term: strongest evidence at 96x240 and 192x480 (near-axis position jitter back to the HLLE level when both face directions are diffused), consistent but not confirmatory at 48x120. Remaining untested: wake shear-layer damage from domain-wide diffusion, a converged shear-diffused 192x480 run, and applying the diffusion only near the shock (a shock sensor) so the wake keeps HLLC's resolution.

## Shock-sensor-gated shear diffusion, wake damage, 100k-iteration 192x480 runs

![Post-shock plateau density along the shock at 192x480 and its deviation from a smooth cubic in y^2.](figures/png/03_plateau_jitter_192.png)
*Post-shock plateau density along the shock at 192x480 and its deviation from a smooth cubic in y^2.*

![Relative density difference to HLLC at 96x240: shear diffusion everywhere against sensor-gated diffusion (wake damage map).](figures/png/04_wake_difference_96.png)
*Relative density difference to HLLC at 96x240: shear diffusion everywhere against sensor-gated diffusion (wake damage map).*

![ParaView render, 192x480 half-plane: density of the HLLC run.](figures/png/pv_density.png)
*ParaView render, 192x480 half-plane: density of the HLLC run.*

![ParaView render, 192x480 half-plane: Mach number of the sensor-gated shear-diffused run.](figures/png/pv_mach.png)
*ParaView render, 192x480 half-plane: Mach number of the sensor-gated shear-diffused run.*


New in `euler2d.c` (`euler2d_v4`; backup `euler2d_pre_sensor.c`): `SHKTHR=t` applies the SHEARI/SHEARJ shear-wave diffusion only on faces
next to a cell whose largest relative pressure difference to a neighbour (`csens`) exceeds `t`. `wake.py ref run...` compares a run to a
reference on the same grid (rms relative density difference in front/wake, wake peak vorticity). Scripts: `run_sensor.sh`.

**Control.** HLLC stopped at 29k / 31k iterations differs from the 30k run by 0.12% rms in the wake, so the wake of the 96x240 HLLC run is steady and larger differences are real.

**96x240 (30000 its), near-axis jitter over |y|<1.5 (30 rays), wake difference vs HLLC**

| variant | position jitter (h) | plateau jitter | wake drho rms |
|---|---|---|---|
| HLLC | 0.133 | 2.74% | - |
| HLLE | 0.060 | 0.96% | 26.5% |
| shear diffusion everywhere | 0.092 | 1.10% | 24.4% |
| shear radial faces only | - | - | 1.4% |
| sensor, t=0.5 | 0.092 | 1.13% | 21.2% |
| sensor, t=2 | 0.091 | 1.14% | 19.0% |
| sensor, t=10 | 0.090 | 1.14% | 2.2% |
| sensor, t=20 | 0.086 | 1.10% | 1.0% |

Diffusing the shear wave everywhere changes the wake as much as HLLE does. With t>=10 the front-shock benefit is kept and the wake stays within 1-2% of HLLC.
Residuals at 30000 its: t=10 7.5e-2, t=20 4.8e-2 (not converged).

**192x480, 100000 its (near axis |y|<0.9, 38 rays; position jitter / plateau jitter)**

| variant | near axis | \|y\|<1.5 | wake drho vs HLLC | mean residual, 80-100k |
|---|---|---|---|---|
| HLLC | 0.084 h / 1.35% | 0.102 h / 1.94% | - | 0.10 |
| shear everywhere | 0.046 h / 0.97% | 0.101 h / 1.45% | 39% | 0.24 |
| sensor t=0.5 | 0.049 h / 0.99% | 0.103 h / 1.51% | 27% | 0.31 |
| sensor t=20 | 0.053 h / 1.10% | 0.120 h / 1.73% | 9.2% | 1.09 |

kappa0 at l=0.1/0.2/0.4 R (CV): HLLC 0.181/0.333/0.425 (0.390); shear everywhere 0.629/0.454/0.427 (0.488); sensor t=0.5 0.628/0.444/0.425 (0.475); sensor t=20 0.623/0.439/0.426 (0.509). Stand-off 0.4470-0.4476 for all.

**Findings and caveats**
- Gating by a shock sensor reproduces the near-axis gain of full shear diffusion (position jitter 0.049-0.053 h vs 0.084 h) at 192x480, as at 96x240. In the wider |y|<1.5 window there is no gain at 192x480 (0.10 h for all); t=20 is slightly worse (0.12 h).
- HLLC at 100k iterations has the same near-axis jitter as at 40k to three digits: the front shock is frozen, so the jitter is a fixed pattern, not a transient.
- None of the 192x480 runs is converged (residual 0.1-1.1; the wake is unsteady). The 192x480 wake differences (9-39%) are therefore an upper-bound-style comparison between unsteady states, not a clean damage measure; the 96x240 numbers, where HLLC is steady, are the cleaner evidence. At 192x480 the ordering is the same (t=20 least change).
- The t=20 192x480 run has the largest residual (1.09), so sensor gating at that threshold may excite wake unsteadiness; not investigated.
- kappa0 at l=0.1 R moves from 0.18 (HLLC) to about 0.63 (all shear variants), i.e. away from and above the smooth-curve value 0.433, and the CV value rises to 0.49-0.51. Reduced jitter did not make kappa0(0.1 R) accurate; l=0.4 R (0.425-0.427) remains the only reliable value. Do not read the shear-diffused kappa0(0.1 R) as better.

## Figures (colour PNGs in `figures/png/`; vector PDFs in `figures/color/` and `figures/bw/`)
The figures above are the paper's colour set, rendered to PNG for the README (`pdftoppm -r 130`). The PDFs, a black-and-white set and the generating scripts (`python-src/make_figs*.py`, `julia-src/figures.jl`, `paraview/render.py`) are in the paths named in the next section.
Note: the half-plane solution is mirrored for the full-plane views; cell centres do not reach y=0, so a thin white strip along the axis is a plotting gap, not data. The wedge-shaped structure in the wake is on the grid's coarse outer rays.

## Paper, Julia figures, colour/B&W figure sets (`paper/`, `julia-src/figures.jl`, `figures/color/`, `figures/bw/`)
- `paper/report_color.pdf` and `paper/report_bw.pdf` (20 pages, two columns, justified, no boxes/rules; the two differ only in the figures). Build: `make -C paper` (sources `paper/main.tex` + `s*.tex`; the colour version defines `\COLORFIGS`).
- Figures: `julia-src/figures.jl` (CairoMakie; `COLOR=1` for the colour set; also an independent Julia shock measurement, `figures/*/julia_results.txt`), `python-src/make_figs_color.py`, `python-src/make_figs_bw.py`, `python-src/make_figs2.py` (residual histories, jitter summary, Monte Carlo; `MODE=bw|color`), `python-src/make_figs3.py` (kappa(y) vs Billig's analytic profile).
- References were checked against ADS / AMS / Springer / Wiley records; DOIs added. Einfeldt (SINUM 25, 294-318, 1988) is confirmed only by one secondary reference list; the Toro textbook was not looked up.
- Corrections made while writing: (1) `analysis_table.txt` had not been regenerated since an earlier session (`analyze_all.py` only prints it); it is now rewritten from the 80-run output (2 OK, 5 STALL, 73 UNCONV). (2) The Monte Carlo was re-run reproducibly (`make_figs2.py`, seed 7): sigma = 0.12 h gives kappa0(0.1 R) = 0.47 +- 0.30, P(<=0.19) = 20.5%; sigma = 0.05 h gives 0.43 +- 0.15, P = 5.6% (the 4% quoted above came from a different set of draws). (3) The curvature scale-space curves are flat to 0.6 R (0.431-0.435); no over-smoothing bias is visible. (4) Error scaling is sigma_kappa ~ sigma_x * sqrt(ds) / ell^(5/2), not ell^-2.

## Time-accurate simulation videos (`videos/`, `scripts/run_video.sh`, `python-src/make_video.py`)
`c-src/euler2d.c` (build `bin/euler2d_v5`; backup of the previous source `c-src/variants/euler2d_pre_snap.c`) gained three environment switches: `GLOBALDT=1` (one global time step = the smallest local one, so the run is time accurate instead of a pseudo-time march to steady state), `SNAP=dt` (write a binary snapshot `snaps/sNNNNN.bin` every `dt` of physical time) and `TMAX=t` (stop time). Without them the solver behaves as before.
`scripts/run_video.sh` runs HLLE + van Albada (primitive reconstruction, impulsive start, 600 / 1200 first-order start-up iterations) at 96x240 to t = 6 (about 21 flow-throughs of 2R/U) and 192x480 to t = 5, 201 snapshots each. `python-src/make_video.py <case>` renders `videos/<case>.mp4` (1920x1080, 20 fps, 10 s): density (full plane, mirrored), Mach number, numerical schlieren, nose zoom, stagnation-line density profile, and live histories of the shock stand-off, wall pressure and stagnation curvature (erf pipeline, l = 0.4 R and 0.2 R) with Billig and the Rayleigh pitot value as references; the data behind the curves is `videos/<case>_history.txt`.
Read from the history files over the last 20% of each run: stand-off 0.4440 (96x240) and 0.4447 (192x480) from a simple midpoint crossing on the stagnation ray (still creeping towards the steady erf-pipeline values 0.4474 / 0.4468, so not yet settled), wall pressure 46.85 / 46.84 (pitot 46.815), kappa0(0.4 R) 0.434 +- 0.001 / 0.442 +- 0.003. The kappa0(0.2 R) trace is visibly noisy, as the noise-floor analysis predicts. These are inviscid, half-plane (mirrored for display) runs; the wake in the video is the symmetric one.
