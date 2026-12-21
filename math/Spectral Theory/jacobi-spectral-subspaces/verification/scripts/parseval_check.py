# Check of (x_h,x_k) = int h k w dlam, w = -2 pi i A B W, W = r+_{n0} - r-_{n0}  (derived first; nothing fitted).
# Derivation: (x_h, psi^+(lam-i0)) = c^+ H(lam-i0), (x_h, psi^-(lam+i0)) = c^- H(lam+i0), A c^+ + B c^- = 0, c^+ = B W, Plemelj.
# It can fail: a wrong sign, a factor 2, conj(w), or A B replaced by |A|^2 are all printed beside it.
import numpy as np
N=2600; n0=12
x=np.arange(0,N+3,dtype=float)
V=lambda x:.5*np.exp(-x/7); q=.8*np.exp(-x/9)-.3*np.exp(-x/3); g=.7*np.exp(-x/8)-.9*np.exp(-x/2.5)
a=1-V(x+.5)/2                         # a[n] = a(n+1/2)
a[2]=1.7; q[3]=-1.1; g[4]=.9; g[1]=-.5  # arbitrary early entries
lam,wt=np.polynomial.legendre.leggauss(3000)
def grid(l,r): return (l+r)/2+(r-l)/2*lam, (r-l)/2*wt
def bump(t,l,r):
    s=(2*t-l-r)/(r-l); return np.exp(-1/np.maximum(1-s*s,1e-300))
def phi(L):
    P=np.zeros((N+2,len(L)),complex); P[1]=1
    for n in range(1,N+1): P[n+1]=((L-q[n]+1j*g[n])*P[n]-(a[n-1]*P[n-1] if n>1 else 0))/a[n]
    return P
def ww(L):
    k=np.arccos(L/2); out=[]
    P=phi(L)[:n0+2]; r=[]
    for s in (1,-1):
        z=np.exp(1j*s*k); y=z.copy()
        for n in range(900,n0-1,-1): y=a[n]**2/(L-q[n+1]+1j*g[n+1]-y)
        r.append(y)
    W=r[0]-r[1]
    A=(a[n0]*P[n0+1]-r[1]*P[n0])/W; B=P[n0]-A
    return A,B,W
for (h,k) in (((-.6,.5),(-.2,.9)),((.3,1.6),(.3,1.6)),((-1.5,-.4),(-1.2,-.1)),((-1.5,-.4),(.1,1.0))):
    L1,w1=grid(*h); L2,w2=grid(*k)
    xh=phi(L1)@(w1*bump(L1,*h)); xk=phi(L2)@(w2*bump(L2,*k))
    lhs=np.sum(xh[1:]*xk[1:]); tail=abs(xh[-50:]).max()
    l,r=max(h[0],k[0]),min(h[1],k[1])
    if l<r:
        L,w=grid(l,r); A,B,W=ww(L); f=w*bump(L,*h)*bump(L,*k)
        rhs=np.sum(f*(-2j*np.pi*A*B*W)); alt=np.sum(f*np.conj(-2j*np.pi*A*B*W)); alt2=np.sum(f*2*np.pi*abs(A)**2*abs(W))
        print(h,k,'sum',np.round(lhs,9),'formula',np.round(rhs,9),'diff %.1e'%abs(lhs-rhs),'| conj',np.round(alt,5),'|A|^2',np.round(alt2,5),'tail %.0e'%tail)
    else: print(h,k,'disjoint: sum %.1e'%abs(lhs),'norms %.3f %.3f'%(np.linalg.norm(xh),np.linalg.norm(xk)),'tail %.0e'%tail)
