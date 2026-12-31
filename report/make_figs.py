"""Figures for report/report.tex. Run from anywhere: python report/make_figs.py"""
import csv,pathlib
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H=pathlib.Path(__file__).resolve().parent; R=H.parent
rd=lambda p:list(csv.DictReader(open(p)))
F=[r for r in rd(R/'results/shockfit_sweep.csv') if (r['Nz'],r['Nth'])==('16','32')]
M,D,K=[np.array([float(r[c]) for r in F]) for c in('M','standoff','kappa0')]
S=[r for r in rd(H/'verify/steady_fit.csv') if r['m']=='13']; sM,sD,sK=[np.array([float(r[c]) for r in S]) for c in('M','standoff','k0')]
C=rd(H/'verify/recheck_captured.csv'); L=rd(H/'verify/localiser_test.csv')
bill=lambda m:(.386*np.exp(4.67/m**2),1.386*np.exp(1.8/(m-1)**.75))
co={float(m):(d,k) for m,d,k in zip(M,D,K)}
print('max |steady-unsteady|: standoff %.1e k0 %.1e'%(max(abs(d-co[m][0]) for m,d in zip(sM,sD)),max(abs(k-co[m][1]) for m,k in zip(sM,sK))))
ms=[r for r in C if r['run'].startswith('ms_')]+[r for r in C if r['run']=='off8_0']
off=np.array([[int(r['run'][-1])/8,float(r['k0_0.4']),float(r['residual'])] for r in C if r['run'].startswith('off8')])
loc=lambda m:np.array([float(r['k0_0.4']) for r in L if float(r['M'])==m and r['mode']=='sharp'])
l6=loc(6); cap=off[:,1]; ok=off[:,2]<1e-3
print('captured mean %.4f sd %.4f se %.4f | conv only mean %.4f | localiser mean %.4f sd %.4f se %.4f | corr %.2f | diff mean %.4f sd %.4f'%(cap.mean(),cap.std(ddof=1),cap.std(ddof=1)/8**.5,cap[ok].mean(),l6.mean(),l6.std(ddof=1),l6.std(ddof=1)/8**.5,np.corrcoef(cap,l6)[0,1],(cap-l6).mean(),(cap-l6).std(ddof=1)))
for q in('0.1','0.2'):
    a=np.array([float(r['k0_'+q]) for r in C if r['run'].startswith('off8')]);b=np.array([float(r['k0_'+q]) for r in L if r['M']=='6' and r['mode']=='sharp']);print(q,'cap sd %.3f loc sd %.3f corr %.2f'%(a.std(ddof=1),b.std(ddof=1),np.corrcoef(a,b)[0,1]))
for r in ms:
    m=float(r['M']);v=loc(m);print(m,r['k0_0.4'],'loc range %.3f-%.3f'%(v.min(),v.max()))
plt.rcParams.update({"font.size":8,"font.family":"STIXGeneral","mathtext.fontset":"stix","axes.spines.top":False,"axes.spines.right":False,"savefig.bbox":"tight","pdf.fonttype":42})
blue,red,grn,gry="#1f4e9c","#c0392b","#1d7a4a","0.45"
fig,ax=plt.subplots(1,3,figsize=(7.1,2.45)); g=np.geomspace(3,20,200)
a=ax[0]; a.plot(g,1/bill(g)[1],'--',c=red,label='Billig'); k=M<=20; a.plot(M[k],K[k],'-',c=blue,label='shock-fitted'); a.plot(sM,sK,'o',ms=3.8,mfc='w',c=blue,label='steady check')
for i,r in enumerate(ms):
    m=float(r['M']);v=loc(m); a.plot([m,m],[v.min(),v.max()],c=gry,lw=3,alpha=.45,solid_capstyle='butt',label='localiser-only range' if i==0 else None)
a.plot([float(r['M']) for r in ms],[float(r['k0_0.4']) for r in ms],'s',ms=3.6,c=grn,label='captured, one offset')
a.set(xscale='log',xlabel='$M_\\infty$',ylabel='$\\kappa_0R$',title='(a) Stagnation curvature',ylim=(.23,.66)); a.legend(fontsize=6.3,frameon=False,loc='upper left',handlelength=1.8,labelspacing=.25)
a=ax[1]; a.axhline(0,c='k',lw=.7); a.plot(M[k],100*(1/bill(M)[1]/K-1)[k],'-o',ms=3,c=red); a.plot(M[k],100*(bill(M)[0]/D-1)[k],'-^',ms=3,c=blue); a.text(9.2,14,'curvature $\\kappa_0$',color=red,ha='right'); a.text(11,-3.7,'stand-off $\\Delta$',color=blue)
a.set(xscale='log',xlabel='$M_\\infty$',ylabel='Billig / shock-fitted $-$ 1  (%)',title='(b) Deviation of the correlation')
for a in ax[:2]: a.set_xticks([3,4,6,10,20],['3','4','6','10','20']); a.minorticks_off()
a=ax[2]; a.axhline(co[6.][1],c=blue,lw=1,label='shock-fitted')
a.plot(off[:,0],l6,'-D',ms=3.2,lw=.8,c=gry,label='localiser only (exact flow)'); a.plot(off[:,0],cap,'-',lw=.8,c=grn); a.plot(off[ok,0],cap[ok],'s',ms=3.8,c=grn,label='captured'); a.plot(off[~ok,0],cap[~ok],'s',ms=3.8,mfc='w',c=grn,label='captured, not converged')
a.set(xlabel='grid offset (cells)',ylabel='$\\kappa_0R$ at $\\ell=0.4R$',title='(c) Eight grid offsets, $M_\\infty=6$',ylim=(.38,.51)); a.legend(fontsize=6.3,frameon=False,loc='upper center',labelspacing=.25)
fig.tight_layout(w_pad=1.2); fig.savefig(H/'fig1.pdf'); fig.savefig(H/'fig1.png',dpi=170)
z=np.load(R/'results/shockfit_shapes.npz'); fig,ax=plt.subplots(1,2,figsize=(3.4,2.3),sharey=True)
def hyp(m,d,rc,y): t=np.tan(np.arcsin(1/m)); return -(1+d)+rc/t**2*(np.sqrt(1+(y*t/rc)**2)-1)
for a,m in zip(ax,(6,20)):
    q=z[f'M{m}_16x32_t60']; x,y=-q[:,1]*np.cos(q[:,0]),q[:,1]*np.sin(q[:,0]); s=y<=1.5; b=hyp(m,*bill(m),y); f=hyp(m,co[m][0],1/co[m][1],y); rms=lambda e:np.sqrt(np.mean(e[s]**2))
    print(m,'shape rms billig %.4f refit %.4f; at y=1.5: billig %.4f refit %.4f'%(rms(x-b),rms(x-f),np.interp(1.5,y,b-x),np.interp(1.5,y,f-x)))
    t=np.linspace(0,np.pi/2,100); a.fill(np.r_[-np.cos(t),0],np.r_[np.sin(t),0],color='.85',lw=0); a.plot(x[s],y[s],c=blue,lw=1.6,label='shock-fitted'); a.plot(b[s],y[s],'--',c=red,lw=1.1,label='Billig'); a.plot(f[s],y[s],':',c='k',lw=1.1,label='hyperbola, reference $\\Delta$, $R_c$'); a.set(aspect='equal',xlabel='$x/R$',title=f'$M_\\infty={m}$',xticks=[-1.5,-1,-.5,0],xlim=(-1.55,0),ylim=(0,1.52))
ax[0].set_ylabel('$y/R$'); h,l=ax[0].get_legend_handles_labels(); fig.legend(h,l,fontsize=6.5,frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(.5,-.06)); fig.tight_layout(); fig.savefig(H/'fig2.pdf'); fig.savefig(H/'fig2.png',dpi=170)
# fig3: flow field; uses a recomputed solution if given:  make_figs.py RUNS_DIR
import sys
if len(sys.argv)>1:
    sys.path.insert(0,str(R/'python-src')); import shockgeom as sg
    nt,nr,m,f=sg.load(pathlib.Path(sys.argv[1])/'off8_0/sol.dat'); c=np.sqrt(1.4*f['p']/f['rho']); ma=np.hypot(f['u'],f['v'])/c
    mir=lambda a,s=1:np.vstack([s*a[::-1],a]); X,Y=mir(f['x']),mir(f['y'],-1)
    fig,ax=plt.subplots(1,2,figsize=(6.2,2.75),sharey=True)
    for a,q,l,cm in zip(ax,(f['rho'],ma),('density $\\rho/\\rho_\\infty$','Mach number'),('viridis','cividis')):
        h=a.pcolormesh(X,Y,mir(q),cmap=cm,shading='gouraud',rasterized=True); a.set(aspect='equal',xlim=(-2,2.2),ylim=(-2,2),xlabel='$x/R$',title=l); fig.colorbar(h,ax=a,shrink=.9)
        t=np.linspace(0,2*np.pi,200); a.fill(np.cos(t),np.sin(t),color='.85',lw=0)
    ax[0].set_ylabel('$y/R$'); fig.tight_layout(); fig.savefig(H/'fig3.pdf',dpi=300)
