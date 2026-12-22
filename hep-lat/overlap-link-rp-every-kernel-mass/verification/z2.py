"""Space links in {1, -1} only (angles 0, pi). Then sin = 0, X commutes with gamma0 and X = X+ (+) X+^dagger with X+ = diag(b) - (cyclic shift with holonomy), b = 1-m or 3-m, so det D = |det (1+V+)/2|^2.
For each L and mass: largest K(u,v)^2/(K(u,u)K(v,v)) over pairs with the same end links. Check against the full matrix first."""
import numpy as np, itertools, sys
from concurrent.futures import ProcessPoolExecutor
from tm import X, Dov, field
pi=np.pi
def k(F,m,n):
    F=np.array(F); N,T=F.shape; Phi=2*pi*(np.arange(n)+.5)/n; A=np.zeros((N,n,T,T),complex); i=np.arange(T)
    A[:,:,i,i]=np.where(F==1,3-m,1-m)[:,None,:]
    s=-np.ones((n,T),complex); s[:,-1]=np.exp(1j*Phi); A[:,:,i,(i+1)%T]+=s[None]
    U,_,V=np.linalg.svd(A); return (abs(np.linalg.det(.5*(np.eye(T)+U@V)))**2).mean(1)
def G(L,m,n=16):
    H=list(itertools.product((0,1),repeat=L)); D=dict(zip(H,k([h[::-1]+h for h in H],m,n)))
    P=[(a,b) for a,b in itertools.combinations(H,2) if a[0]==b[0] and a[-1]==b[-1]]
    return [(x*x/(D[a]*D[b]),a,b,x,D[a],D[b]) for (a,b),x in zip(P,k([a[::-1]+b for a,b in P],m,n))]
def job(z): L,m=z; return L,m,G(L,m)
if __name__=="__main__":
    u,v=(1,0,1),(1,1,1); full=[np.mean([np.linalg.det(Dov(X(field(np.array(a)*pi,np.array(b)*pi),t,.9))[0]).real for t in 2*pi*(np.arange(16)+.5)/16]) for a,b in ((u,v),(u,u),(v,v))]
    print("full",full,"split",k([u[::-1]+v,u+u,v+v],.9,16))
    ms=np.round(np.arange(.02,2,.02)+.001,3); L_=(3,4,5)
    with ProcessPoolExecutor(8) as ex: R=list(ex.map(job,[(L,m) for L in L_ for m in ms],chunksize=4))
    for L in L_:
        r=[(m,x) for l,m,x in R if l==L]; top=[max(x) for _,x in r]; ok=[t[0]>1.0001 for t in top]
        print(f"{2*L}x1: ratio > 1 at {sum(ok)} of {len(ok)} masses; not at", [m for (m,_),o in zip(r,ok) if not o][:12])
        for i in range(0,len(ms),11): t=top[i]; print(f"   m={ms[i]:.3f} {t[0]:8.3f} u={t[1]} v={t[2]} Kuv {t[3]:.3g} Kuu {t[4]:.3g} Kvv {t[5]:.3g}")
        cov={}
        for (m,x) in r:
            for t in x:
                if t[0]>1.0001: cov.setdefault((t[1],t[2]),[]).append(m)
        for p,c in sorted(cov.items(),key=lambda z:-len(z[1]))[:4]: print("   pair",p,"covers",len(c),"masses,",min(c),"to",max(c))
