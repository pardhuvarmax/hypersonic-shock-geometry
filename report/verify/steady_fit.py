"""Independent check: steady conservative Euler (div F=0) + RH + wall, spectral least squares (Gauss-Newton).
Shares no code with shockfit.py. Units rho_inf=1,a_inf=1. theta from upstream axis; y=r sin, x=-r cos."""
import sys,numpy as np
from numpy.polynomial import chebyshev as C
G=1.4
def setup(m,n,tm):
    zc=(1-np.cos(np.pi*np.arange(m+3)/(m+2)))/2; tc=tm*np.sin(np.pi/2*(np.arange(n+3))/(n+2))   # collocation, z=0 wall..1 shock
    q=tc**2/tm**2
    A=C.chebvander(2*zc-1,m-1); dA=np.array([C.chebval(2*zc-1,C.chebder(np.eye(m)[k])) if k else 0*zc for k in range(m)]).T*2
    B=C.chebvander(2*q-1,n-1); dBq=np.array([C.chebval(2*q-1,C.chebder(np.eye(n)[k])) if k else 0*q for k in range(n)]).T*2
    dB=dBq*(2*tc/tm**2)[:,None]
    O=B*tc[:,None]; dO=dB*tc[:,None]+B
    return zc,tc,A,dA,B,dB,O,dO
def resid(X,M,m,n,S):
    zc,tc,A,dA,B,dB,O,dO=S; mn=m*n
    a=[X[k*mn:(k+1)*mn].reshape(m,n) for k in range(4)]; h=B@X[4*mn:]; hp=dB@X[4*mn:]
    f=[A@a[0]@B.T,A@a[1]@B.T,A@a[2]@B.T,A@a[3]@O.T]; fz=[dA@a[0]@B.T,dA@a[1]@B.T,dA@a[2]@B.T,dA@a[3]@O.T]; ft=[A@a[0]@dB.T,A@a[1]@dB.T,A@a[2]@dB.T,A@a[3]@dO.T]
    (R,Pp,u,v)=f; r=1+zc[:,None]*h
    def cons(R,P,u,v):
        H=G/(G-1)*P/R+.5*(u*u+v*v); return (R*u,R*u*u+P,R*u*v,R*u*H),(R*v,R*u*v,R*v*v+P,R*v*H)
    # derivatives by product rule through complex step-free linearisation
    def d(fs,ds):
        e=1e-30; F,Gt=cons(*[x+1j*e*y for x,y in zip(fs,ds)]); return [x.imag/e for x in F],[x.imag/e for x in Gt]
    F,Gt=cons(*f); Fz,Gz=d(f,fz); Ft,GtT=d(f,ft); out=[]
    zt=-zc[:,None]*hp/h
    src=[0*R,-(R*v*v+Pp),R*u*v,0*R]
    U2=M*M
    for k in range(4):
        e=Fz[k]/h+F[k]/r+(GtT[k]+Gz[k]*zt)/r+src[k]/r
        out.append((e/(M if k==0 else U2 if k<3 else M**3)).ravel()*.3)
    out.append(3*u[0]/M)
    # RH at shock, normal ~ (1,-h'/r)
    rs=1+h; nr=1.; nt=-hp/rs; ui=-M*np.cos(tc); vi=M*np.sin(tc); o=np.ones_like(tc)
    Fi,Gi=cons(o,o/G,ui,vi)
    for k in range(4): out.append(3*((F[k][-1]-Fi[k])*nr+(Gt[k][-1]-Gi[k])*nt)/(M if k==0 else U2 if k<3 else M**3))
    return np.concatenate(out)
def solve(M,m,n,tm,X0,it=30):
    S=setup(m,n,tm); X=X0.copy(); r=resid(X,M,m,n,S)
    for k in range(it):
        J=np.empty((r.size,X.size))
        for i in range(X.size):
            e=1e-6*max(1,abs(X[i])); Y=X.copy();Y[i]+=e;Z=X.copy();Z[i]-=e; J[:,i]=(resid(Y,M,m,n,S)-resid(Z,M,m,n,S))/(2*e)
        dX=np.linalg.lstsq(J,-r,rcond=1e-13)[0]; s=1.
        while s>1e-3:
            rn=resid(X+s*dX,M,m,n,S)
            if np.isfinite(rn).all() and rn@rn<r@r: break
            s/=2
        else: break
        X=X+s*dX; done=np.abs(s*dX).max()<1e-9; r=rn
        if done: break
    return X,np.sqrt(np.mean(r**2)),S
def geom(X,m,n,tm):
    c=X[4*m*n:]; q=-1.; h=C.chebval(q,c); dh=C.chebval(q,C.chebder(c))*2/tm**2   # dh/d(theta^2)
    return h,(1+h-2*dh)/(1+h)**2
def guess(M,m,n,tm,seed=None):
    zc,tc,A,dA,B,dB,O,dO=setup(m,n,tm); Z=zc[:,None]; ga=(G+1)*M*M/((G-1)*M*M+2); ps=(2*G*M*M-(G-1))/(G+1)/G
    h=.45+.35*tc**2; R=ga*(1-.45*np.minimum(tc,1.1)**2/1.2)+0*Z; P=ps*(np.cos(tc)**2*.9+.1)+0*Z
    b=np.arctan((np.gradient(h,tc))/(1+h)); un=-M*np.cos(tc+0*b)/ga; u=Z*un; v=M*np.sin(tc)*(.45+.55*Z)
    pin=lambda F,Bb: np.linalg.pinv(A)@F@np.linalg.pinv(Bb).T
    return np.r_[pin(R,B).ravel(),pin(P,B).ravel(),pin(u,B).ravel(),pin(v,O).ravel(),np.linalg.pinv(B)@h]
if __name__=="__main__":
    import csv,pathlib
    rows=[]
    for m,n,deg in ((9,8,58),(11,9,58),(13,11,58),(11,9,65)):
        tm=np.radians(deg); X=guess(6,m,n,tm); X6=None
        for M in (6,5,4,7,8,10,12,14,16,18,20):
            if M==7: X=X6
            X,r,S=solve(M,m,n,tm,X); d,k=geom(X,m,n,tm); X6=X.copy() if M==6 else X6
            rows.append([M,m,n,deg,f"{r:.2e}",f"{d:.7f}",f"{k:.7f}"]); print(*rows[-1],flush=True)
    with open(pathlib.Path(__file__).with_name('steady_fit.csv'),'w',newline='') as f:
        w=csv.writer(f); w.writerow('M m n theta_max rms standoff k0'.split()); w.writerows(rows)
