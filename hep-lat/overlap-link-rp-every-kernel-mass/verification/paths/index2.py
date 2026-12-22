"""Used by follow.py and follow_guarded.py (functions Hop, idx, crossing). Index of the overlap operator = -(1/2) sum of signs of the eigenvalues of H = g5 X, over all crossing links; two (or Ns) space sites, fields uniform in space.
Prints, for the end pair, the set of index values with their share; for the diagonal along the path, smallest |eig H| over crossing links and index values."""
import numpy as np, sys
from scan2 import s1,s2,I,pi
s3=np.diag([1.,-1.])
def Hop(u,v,cr,m,Ns):
    L=len(u); T=2*L; ring=np.r_[np.asarray(u)[::-1],v]; n=len(cr); A=np.zeros((n,T,Ns,2,T,Ns,2),complex)
    for t in range(T):
        for x in range(Ns):
            A[:,t,x,:,t,x,:]+=(2-m)*I; y=(x+1)%Ns; h=np.exp(1j*ring[t]); A[:,t,x,:,t,y,:]-=.5*(I-s2)*h; A[:,t,y,:,t,x,:]-=.5*(I+s2)*np.conj(h)
            r=(t+1)%T; c=np.ones(n,complex)
            if t==L-1: c=np.exp(1j*cr[:,0,x])
            if t==T-1: c=-np.exp(1j*cr[:,1,x])
            A[:,t,x,:,r,x,:]-=.5*(I-s1)*c[:,None,None]; A[:,r,x,:,t,x,:]-=.5*(I+s1)*np.conj(c)[:,None,None]
    g=1j*s1@s2; g=g/np.sqrt((g@g)[0,0]); return np.einsum('ab,ntxbuyc->ntxauyc',g,A).reshape(n,2*T*Ns,2*T*Ns)
def idx(u,v,cr,m,Ns=2):
    e=np.linalg.eigvalsh(Hop(u,v,cr,m,Ns)); return np.round(-.5*np.sign(e).sum(1)).astype(int),np.abs(e).min(1)
def crossing(n,Ns,rng):
    if Ns==1: P=2*pi*rng.random(n); return np.stack([np.zeros((n,1)),P[:,None]],1)
    c=2*pi*rng.random((n,2,Ns)); k=n//3
    c[:k]=pi*rng.integers(0,2,(k,2,Ns))+.3*rng.normal(size=(k,2,Ns))+2*pi*rng.random((k,1,1))*np.array([0,1])[None,:,None]      # near the +-pi corners
    j=np.arange(Ns)*2*pi/Ns; c[k:2*k]=(rng.integers(-1,2,(k,2,1))*j[None,None,:])+.3*rng.normal(size=(k,2,Ns))+2*pi*rng.random((k,1,1))*np.array([0,1])[None,:,None]; return c
if __name__=='__main__':
    m=float(sys.argv[1]); Ns=int(sys.argv[2]); rng=np.random.default_rng(3); n=3000; cr=crossing(n,Ns,rng)
    fam={'step 0^a,y,(pi)':lambda a,y:np.r_[[0.]*a,y,pi]/Ns,'step 0^a,y':lambda a,y:np.r_[[0.]*a,y]/Ns,'ramp':lambda a,y:y/Ns*np.arange(a+1)/a}
    for a in (3,4):
        for nm,F in fam.items():
            for y in (pi/2,3*pi/4,pi):
                ix,g=idx(F(a,-y) if 'pi)' not in nm else np.r_[[0.]*a,-y,-pi]/Ns,F(a,y),cr,m,Ns); vals,ct=np.unique(ix,return_counts=True)
                print('m %.1f Ns %d a %d %-16s y %.2f index values %s'%(m,Ns,a,nm,y,dict(zip(vals.tolist(),np.round(ct/n,3).tolist()))),end=' | ')
                z=[idx(F(a,s),F(a,s),cr[::4],m,Ns) for s in (0.,y/2,y)]; print('diag: min|eig H|',' '.join('%.1e'%q[1].min() for q in z),'index',[np.unique(q[0]).tolist() for q in z],flush=True)
