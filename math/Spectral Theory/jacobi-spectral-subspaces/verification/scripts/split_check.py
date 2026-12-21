# Prediction (written before the run): u = d1 - x_{h/w}, h = 1 on I' = [-.5,.5], support [-1.1,1.1].
#  ||(T-z)^-1 u|| stays bounded as z -> I' from both sides; ||(T-z)^-1 d1|| grows like eps^(-1/2) there.
#  At lam = .85 (transition, 0<h<1) and 1.5 (h = 0) u's norm must still grow. Control: w -> conj(w), or w/2: growth comes back in I'.
import numpy as np
from scipy.linalg import solve_banded
N=12000; n0=12
x=np.arange(0,N+3,dtype=float)
V=lambda x:.5*np.exp(-x/7); q=.8*np.exp(-x/9)-.3*np.exp(-x/3); g=.7*np.exp(-x/8)-.9*np.exp(-x/2.5)
a=1-V(x+.5)/2; a[2]=1.7; q[3]=-1.1; g[4]=.9; g[1]=-.5
gl,wt=np.polynomial.legendre.leggauss(400)
ed=np.linspace(-1.1,1.1,61); L=np.concatenate([(l+r)/2+(r-l)/2*gl for l,r in zip(ed[:-1],ed[1:])]); W8=np.concatenate([(r-l)/2*wt for l,r in zip(ed[:-1],ed[1:])])
def E(t): return np.where(t>0,np.exp(-1/np.maximum(t,1e-12)),0)
def step(t): return E(t)/(E(t)+E(1-t))
h=step((1.1-abs(L))/.6)
def wfun(L):
    P=np.zeros((n0+2,len(L)),complex); P[1]=1
    for n in range(1,n0+1): P[n+1]=((L-q[n]+1j*g[n])*P[n]-(a[n-1]*P[n-1] if n>1 else 0))/a[n]
    k=np.arccos(L/2); r=[]
    for s in(1,-1):
        y=np.exp(1j*s*k)
        for n in range(900,n0-1,-1): y=a[n]**2/(L-q[n+1]+1j*g[n+1]-y)
        r.append(y)
    W=r[0]-r[1]; A=(a[n0]*P[n0+1]-r[1]*P[n0])/W; return -2j*np.pi*A*(P[n0]-A)*W
w=wfun(L); M=2500   # x_h is negligible beyond
def xvec(gf):
    out=np.zeros(N,complex); p0=np.zeros(len(L),complex); p1=np.ones(len(L),complex); c=W8*gf
    for n in range(1,M+1):
        out[n-1]=c@p1; p0,p1=p1,((L-q[n]+1j*g[n])*p1-(a[n-1]*p0 if n>1 else 0))/a[n]
    return out
d1=np.zeros(N,complex); d1[0]=1
vecs={'d1':d1,'u':d1-xvec(h/w),'conj w':d1-xvec(h/np.conj(w)),'w*2':d1-xvec(h/w/2)}
print('min|w| on support %.3f, tail of x: %.1e'%(abs(w).min(),abs(d1-vecs['u'])[M-50:M].max()))
n=np.arange(1,N+1); B=np.zeros((3,N),complex); B[0,1:]=a[1:N]; B[2,:-1]=a[1:N]
for lam in(.0,.3,.85,1.5):
    for eps in(.04,.01,.0025,-.04,-.01,-.0025):
        B[1]=q[1:N+1]-1j*g[1:N+1]-(lam+1j*eps)
        X=solve_banded((1,1),B,np.array(list(vecs.values())).T)
        print('lam %.2f eps %+.4f '%(lam,eps),'  '.join('%s %.3f'%(k,v) for k,v in zip(vecs,np.linalg.norm(X,axis=0))))
