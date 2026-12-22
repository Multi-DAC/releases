"""Section 7, finite beta on three space sites: the same five half fields as gram_finite_beta.py, with K_infinity in place of the sampled K_beta (64 and 128 holonomy angles)."""
import numpy as np
from section5 import detD,ring
pi=np.pi; eps=.1; F=[np.array([eps]*3+[y+eps,pi+eps]) for y in np.linspace(-pi/2,pi/2,5)]
for Ns,nP in ((3,64),(3,128)):
    U0=np.zeros((nP,10,1)); U0[:,-1,0]=2*pi*(np.arange(nP)+.5)/nP; G=np.zeros((5,5))
    for i in range(5):
        for j in range(5): G[i,j]=np.mean(np.prod([detD((ring(F[i],F[j])+2*pi*k/Ns)[:,None],U0,1.)[0] for k in range(Ns)],0))
    d=np.sqrt(np.diag(G)); print(Ns,nP,"limit, 5 fields: lowest normalised eigenvalue",np.linalg.eigvalsh(G/np.outer(d,d))[0])
