"""Localiser-only test: exact shock-fitted flow -> cell averages on the C grid (8 offsets) -> user's erf localiser + spline.
sharp: true cell averages (one mixed cell). smear: density blended over ~2 cells symmetric in radius around the true shock.
Any kappa error here is the measurement's, not the Euler solver's."""
import sys; import pathlib; HERE=pathlib.Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parent.parent/'python-src')]
import csv, numpy as np, steady_fit as indep, shockloc as sl
from compare_loc import kappa0_phys
from numpy.polynomial import chebyshev as C
def flow(M,m=9,n=8,deg=75):
    tm=np.radians(58); X=indep.guess(6,m,n,tm); 
    for q in ([6] if M==6 else [q for q in (6,7,8,10,12,14,16,20) if q<=M] if M>6 else [6,5,4]): X,_,_=indep.solve(q,m,n,tm,X)
    return X,m,n,tm
def field(X,M,m,n,tm,r,t):
    t=np.minimum(t,tm*1.0); q=2*t*t/tm**2-1; h=C.chebval(q,X[4*m*n:]); z=(r-1)/h; inside=z<=1; zz=np.clip(z,0,1)
    A=X[:m*n].reshape(m,n);P=X[m*n:2*m*n].reshape(m,n)
    rho=np.where(inside,C.chebval2d(2*zz-1,q,A),1.); p=np.where(inside,C.chebval2d(2*zz-1,q,P)*G,1.); return rho,p,1+h
G=1.4
def grid(M,Nt=96,Nr=240,d=0.):
    rm=4. if M<8 else 5.; e=np.arange(Nr+1)/Nr; r=1+(rm-1)*(np.exp(2*e)-1)/(np.exp(2)-1); r2=r.copy(); r2[1:-1]+=d*np.diff(r)[1:]; return r2,np.pi*np.arange(Nt+1)/Nt
def run(M,XX,d,mode,Nt=96,Nr=240):
    X,m,n,tm=XX; r,t=grid(M,Nt,Nr,d); ns=20; s=(np.arange(ns)+.5)/ns; nt=4; st=(np.arange(nt)+.5)/nt
    T=(t[:-1,None]+np.diff(t)[:,None]*st); Rr=(r[:-1,None]+np.diff(r)[:,None]*s); keep=t[1:]<=tm
    rho=np.ones((Nt,Nr));p=np.ones((Nt,Nr))
    for i in np.nonzero(keep)[0]:
        a=0;b=0
        for tt in T[i]:
            q,w,Rs=field(X,M,m,n,tm,Rr,np.full(Rr.shape,tt))
            if mode=='smear':
                from scipy.special import erf
                hh=np.interp(Rs.flat[0],.5*(r[1:]+r[:-1]),np.diff(r)); dn,pd,_=field(X,M,m,n,tm,np.minimum(Rr,Rs-1e-9),np.full(Rr.shape,tt)); f=.5*(1-erf((Rr-Rs)/(1.0*hh))); q=1+(dn-1)*f; w=1+(pd-1)*f
            a=a+(q*Rr).mean(1)/Rr.mean(1);b=b+(w*Rr).mean(1)/Rr.mean(1)
        rho[i]=a/nt;p[i]=b/nt
    c=lambda f:.25*(f[:-1,:-1]+f[1:,:-1]+f[1:,1:]+f[:-1,1:]); x=c(-np.cos(t)[:,None]*r);y=c(np.sin(t)[:,None]*r)
    f=dict(x=x[keep],y=y[keep],rho=rho[keep],p=p[keep],u=0*x[keep],v=0*x[keep])
    pts=sl.localise_all(f,Nr,rmax=r[-1]); return [kappa0_phys(pts,e)[0] for e in (.1,.2,.4)]+[kappa0_phys(pts,.2)[1]]
if __name__=="__main__":
    rows=[]
    for M in (4,6,7,10,12,20):
        XX=flow(M); dl,k=indep.geom(XX[0],*XX[1:])
        for mode in ('sharp','smear') if M in (6,20) else ('sharp',):
            for q in range(8):
                v=run(M,XX,q/8,mode); rows.append([M,mode,q/8,f"{k:.6f}",f"{dl:.6f}"]+[f"{x:.6f}" for x in v])
            a=np.array([r[5:] for r in rows[-8:]],float); print(f"M={M} {mode} true {k:.4f} offset0 {a[0,2]:.4f} mean {a[:,2].mean():.4f} sd {a[:,2].std(ddof=1):.4f} range {a[:,2].min():.4f}-{a[:,2].max():.4f}",flush=True)
    with open(HERE/'localiser_test.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow('M mode offset k0_exact standoff_exact k0_0.1 k0_0.2 k0_0.4 standoff'.split()); w.writerows(rows)
