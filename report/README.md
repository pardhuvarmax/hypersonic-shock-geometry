# Technical report

`report.pdf` (4 pages): *Stagnation curvature of the inviscid cylinder bow shock*. Not peer reviewed.

Run from the repository root:

| Command | Output |
|---|---|
| `python report/verify/steady_fit.py` | `steady_fit.csv`: independent steady shock-fitted solver |
| `python report/verify/localiser_test.py` | `localiser_test.csv`: localiser applied to the exact flow |
| `python report/verify/recheck_captured.py RUNS_DIR` | `recheck_captured.csv`: recomputed captured runs against the stored tables |
| `python report/make_figs.py RUNS_DIR` | `fig1.pdf`, `fig2.pdf`, `fig3.pdf` (`fig3` only if `RUNS_DIR` is given) |
| `cd report && pdflatex report.tex` (twice) | `report.pdf` |

`RUNS_DIR` holds one folder per run (`ms_M<M>`, `off8_<k>`, `gm_M<M>_48`), each with `sol.dat` and `residual.log`.
