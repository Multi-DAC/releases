"""m = 1, links 1 and -1 only. Claim: with at least one link equal to 1 on the ring,
   det D[Phi] = |1 -+ e^{i Phi}|^2 * prod over runs of a_n^2 / 4^N,  n = length of each run of -1 links,
   so mean over Phi = 2 prod a_n^2 / 4^N.  a_n = det(1 + V_n), V_n the n x n corner of the polar part of a bidiagonal chain."""
import numpy as np, mpmath as mp, sys
from full import *
mp.mp.dps=40
def a(n):
    if n==0: return mp.mpf(1)
    # columns e_0..e_n (e_0 has b=0, the others b=2); X e_t = b_t e_t - e_{t+1}; rows 1..n+1
    C=mp.matrix(n+1,n+1)                     # row index r=1..n+1 -> r-1
    for t in range(n+1):
        if t>0: C[t-1,t]=2
        C[t,t]+=-1
    A=C.T*C; E,Q=mp.eigsy(A)
    V=C*Q*mp.diag([1/mp.sqrt(e) for e in E])*Q.T     # rows 1..n+1, columns 0..n
    T=mp.matrix(n,n)                          # restrict to rows and columns 1..n
    for r in range(1,n+1):
        for c in range(1,n+1): T[r-1,c-1]=V[r-1,c]
    return mp.det(mp.eye(n)+T)
A=[a(n) for n in range(0,13)]
print("n, a_n, a_n/a_{n-1}, a_n^2/(a_{n-1}a_{n+1})")
for n in range(13):
    print(n, mp.nstr(A[n],15), mp.nstr(A[n]/A[n-1],12) if n else '', mp.nstr(A[n]**2/(A[n-1]*A[n+1]),12) if 0<n<12 else '')
def runs(r):
    N=len(r); z=[i for i in range(N) if abs(r[i])<1e-9]
    if not z: return None
    k=z[0]; q=[r[(k+i)%N] for i in range(N)]; out=[];c=0
    for x in q[1:]+[0.0]:
        if x: c+=1
        elif c: out.append(c); c=0
    return out
rng=np.random.default_rng(1); worst=0
for it in range(400):
    N=2*int(rng.integers(2,7)); r=[float(np.pi*x) for x in rng.integers(0,2,N)]
    R=runs(r)
    if R is None: continue
    k=np.mean([detD(r,2*np.pi*(j+.5)/8,1.0)[0] for j in range(8)])
    p=2*float(mp.fprod([A[n]**2 for n in R]))/4**N if max(R+[0])<=12 else None
    worst=max(worst,abs(k/p-1))
print("400 random rings, N=4..12: largest relative error of the product formula",worst)
