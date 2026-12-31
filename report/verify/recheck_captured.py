"""Re-measure freshly recomputed captured runs and compare with the stored tables.  usage: recheck_captured.py RUNS_DIR
RUNS_DIR holds one folder per run (ms_M<M>, off8_<k>, gm_M<M>_48), each with sol.dat and residual.log."""
import csv,pathlib,sys
HERE=pathlib.Path(__file__).resolve().parent; ROOT=HERE.parent.parent; sys.path.insert(0,str(ROOT/'python-src'))
import numpy as np
from measure import measure
G=1.4; pit=lambda M:((G+1)**2*M*M/(4*G*M*M-2*(G-1)))**(G/(G-1))*(1-G+2*G*M*M)/(G+1)
old={r['run']:(float(r['standoff']),float(r['k0_0.40'])) for r in csv.DictReader(open(ROOT/'results/gridmach_table.csv'))}
for r in np.loadtxt(ROOT/'videos/mach_sweep_table.txt'): old[f'ms_M{r[0]:g}']=(r[2],r[4])
rows=[]
for d in sorted(pathlib.Path(sys.argv[1]).iterdir()):
    if d.name not in old or not (d/'sol.dat').exists() or not (d/'sol.dat').stat().st_size: continue
    o,_=measure(d/'sol.dat'); res=float((d/'residual.log').read_text().split()[-1]); s,k=old[d.name]
    rows.append([d.name,o['Mach'],o['Nt'],o['Nr'],f'{res:.3e}']+[f'{x:.6f}' for x in (o['standoff'],s,o['k0_0.10'],o['k0_0.20'],o['k0_0.40'],k)]); print(*rows[-1],flush=True)
with open(HERE/'recheck_captured.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow('run M Nt Nr residual standoff standoff_stored k0_0.1 k0_0.2 k0_0.4 k0_0.4_stored'.split()); w.writerows(rows)
