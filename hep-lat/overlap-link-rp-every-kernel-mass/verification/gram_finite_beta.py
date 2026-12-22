"""Section 7, finite beta on three space sites: full operator, 10 x 3, m = 1. Gram matrix of K_beta on the five half fields (eps, eps, eps, eps+y, eps+pi), eps = 0.1, y = 0, +-pi/4, +-pi/2,
with 1200 sampled sets of crossing links (ten seeds of 120); lowest eigenvalue after scaling to unit diagonal, jackknife error over the seeds. K(-,+) is the entry for y = -pi/2, pi/2."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
pi=np.pi
def gram(z):
    seed,beta,n=z; from section5 import detD,ring
    m,a,eps,Ns=1.,3,.1,3; rng=np.random.default_rng(seed); X=np.zeros((0,6))
    while len(X)<n:                                                  # rejection sampling of exp(-beta S_cross), alpha_x and gamma_x
        prec=4*beta/pi**2; g=beta>2                                      # 1-cos d >= 2 d^2/pi^2 on |d|<=pi, so the log weight is <= 0
        d=rng.normal(0,1/np.sqrt(prec),(20000,4)) if g else rng.uniform(-pi,pi,(20000,4)); c=rng.uniform(0,2*pi,(20000,2))
        al=np.stack([c[:,0],c[:,0]+d[:,0],c[:,0]+d[:,0]+d[:,1]],1); ga=np.stack([c[:,1],c[:,1]+d[:,2],c[:,1]+d[:,2]+d[:,3]],1)
        s=sum(1-np.cos(z[:,i]-z[:,(i+1)%3]) for z in (al,ga) for i in range(3)); lw=-beta*s+(prec*(d**2).sum(1)/2 if g else 0)
        inn=(np.abs(d)<=pi).all(1); assert lw[inn].max()<1e-9; X=np.r_[X,np.c_[al,ga][inn&(np.log(rng.uniform(size=20000))<lw)]]
    X=X[:n]; U0=np.zeros((n,10,3)); U0[:,4]=X[:,:3]; U0[:,9]=X[:,3:]; ys=np.linspace(-pi/2,pi/2,5); F=[np.array([eps]*a+[y+eps,pi+eps]) for y in ys]; G=np.zeros((5,5))
    for i in range(5):
        for j in range(5): G[i,j]=detD(np.repeat(ring(F[i],F[j])[:,None],3,1),U0,m)[0].mean()
    return G,lw[inn].max()
if __name__=="__main__":
    with ProcessPoolExecutor(5) as ex:
        for beta in (1.,8.,64.):
            R=list(ex.map(gram,[(s,beta,120) for s in range(10)])); G=np.array([r[0] for r in R]); lo=lambda G:np.linalg.eigvalsh((lambda H:H/np.sqrt(np.outer(np.diag(H),np.diag(H))))((G+G.T)/2))[0]
            jk=np.array([lo(np.delete(G,i,0).mean(0)) for i in range(10)]); print(f"10x3, m=1, beta={beta:g}: lowest normalised eigenvalue {lo(G.mean(0)):.4f} +- {np.sqrt(.9*((jk-jk.mean())**2).sum()*10/10):.4f}; K(-,+) normalised {G.mean(0)[0,-1]/np.sqrt(G.mean(0)[0,0]*G.mean(0)[-1,-1]):.3f}; largest log weight {max(r[1] for r in R):.2f}",flush=True)
