"""Used by index2.py (the gamma matrices). Two space sites, finite beta. Half fields uniform in space: link angle u_t at both sites. Crossing links (alpha_x),(gamma_x) arbitrary: up to gauge 3 numbers Phi, da, dg.
Question A: is det X[theta u, crossing, v] < 0 for ALL crossing links at some pair (index odd, so K=0)?  Question B: is det X[theta u, crossing, u] > 0 for all crossing links along a path joining them?"""
import numpy as np, sys
s1=np.array([[0,1],[1,0]],complex); s2=np.array([[0,-1j],[1j,0]]); I=np.eye(2); pi=np.pi
def detX(u,v,cr,m,Ns=2):
    """cr (n,2,Ns): angles of the temporal links at the near plane (t=-1->0... seam a) and far plane; ring of space links: theta u then v"""
    L=len(u); T=2*L; ring=np.r_[np.asarray(u)[::-1],v]; n=len(cr); A=np.zeros((n,T,Ns,2,T,Ns,2),complex)
    for t in range(T):
        for x in range(Ns):
            A[:,t,x,:,t,x,:]+=(2-m)*I; y=(x+1)%Ns; h=np.exp(1j*ring[t]); A[:,t,x,:,t,y,:]-=.5*(I-s2)*h; A[:,t,y,:,t,x,:]-=.5*(I+s2)*np.conj(h)
            r=(t+1)%T; c=np.ones(n,complex)
            if t==L-1: c=np.exp(1j*cr[:,0,x])
            if t==T-1: c=-np.exp(1j*cr[:,1,x])
            A[:,t,x,:,r,x,:]-=.5*(I-s1)*c[:,None,None]; A[:,r,x,:,t,x,:]-=.5*(I+s1)*np.conj(c)[:,None,None]
    return np.linalg.det(A.reshape(n,2*T*Ns,2*T*Ns)).real
def grid(n,off=0.):
    g=2*pi*(np.arange(n)+off)/n; P,a,c=[z.ravel() for z in np.meshgrid(g,g,g,indexing='ij')]; return np.stack([np.stack([a/2,-a/2],1),np.stack([P+c/2,P-c/2],1)],1)
if __name__=='__main__':
    cr=np.concatenate([grid(10),grid(10,.5)]); m=float(sys.argv[1])
    for a in (2,3,4):
        for nm,F in (('step 0^a,y/2,(pi/2)',lambda y:[0.]*a+[y/2,pi/2]),('step 0^a,y/2',lambda y:[0.]*a+[y/2]),('ramp',lambda y:list(y/2*np.arange(a+1)/a))):
            yy=(pi/2,pi) ; best=None
            for y in yy:
                d=detX(F(-y),F(y),cr,m); s=np.abs(d).max(); D=[detX(F(z),F(z),cr,m) for z in np.linspace(-y,y,9)]; mn=min(e.min()/np.abs(e).max() for e in D)
                print('m %.1f a %d %-22s y %.2f: det X at the end pair: max/|max| %+.4f, negative %5.1f%% ; diagonal: min/|max| %+.2e'%(m,a,nm,y,d.max()/s,100*(d<0).mean(),mn),flush=True)
