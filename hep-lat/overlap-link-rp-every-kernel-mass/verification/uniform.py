"""Theorem 8 (m<1, large beta, length independent of N_s): from which a do its three conditions hold for EVERY real shift eta (so for every N_s)?
(i) M = S(pi+eta)S(y+eta)S(eta)^a is never conformal for |y|<=pi/2; F=(M11-M22, M12+M21)/|M| has two components on a two-dimensional domain, so zeros are isolated points:
    they are found by the winding of F round each grid cell, not by the size of F on the grid. (ii) the same at y=0 on a finer eta grid (min|F|). (iii) the number f of Theorem 1 with c=1, and p^(a+1) q < 1.
Can fail: small a must fail at small m. Prints the smallest a from which all hold up to a=60."""
import numpy as np,sys
pi=np.pi
def S(al,m): b=2-m-np.cos(al); s=np.sin(al); o=np.ones_like(b); return np.stack([np.stack([o,-s],-1),np.stack([-s,b*b+s*s],-1)],-2)
nz=lambda M:M/np.linalg.norm(M,axis=(-1,-2),keepdims=True)
F=lambda M:(lambda N:(N[...,0,0]-N[...,1,1])+1j*(N[...,0,1]+N[...,1,0]))(nz(M))
def run(m,ne,ny):
    K=np.linspace(0,2*pi,ne+1); Y=np.linspace(-pi/2,pi/2,ny+1); H=S(pi+K,m)[:,None]@S(K[:,None]+Y[None],m); K2=np.linspace(0,2*pi,20001); H2=S(pi+K2,m)@S(K2,m); P=np.broadcast_to(np.eye(2),(ne+1,2,2)); P2=np.broadcast_to(np.eye(2),(20001,2,2)); rows=[]
    p,q,k=(1-m)**2,(3-m)**2,2-m
    for a in range(1,61):
        P=nz(S(K,m)@P); P2=nz(S(K2,m)@P2); f=F(H@P[:,None]); d=lambda x,y:np.angle(y/x)
        w=d(f[:-1,:-1],f[1:,:-1])+d(f[1:,:-1],f[1:,1:])+d(f[1:,1:],f[:-1,1:])+d(f[:-1,1:],f[:-1,:-1]); n0=int((np.abs(w)>pi).sum()); step=max(np.abs(d(f[:-1],f[1:])).max(),np.abs(d(f[:,:-1],f[:,1:])).max())
        g=1-p**(2*a)-q**2+(k*k+1)**2*p**(2*a)*q**2+2*k*k*p**a*q
        rows.append((a,n0,np.abs(f).min(),step,np.abs(F(H2@P2)).min(),g<0 and p**(a+1)*q<1))
    ok=[r[1]==0 and r[2]>1e-4 and r[4]>1e-4 and r[5] for r in rows]; bad=[i+1 for i,o in enumerate(ok) if not o]; a0=max(bad)+1 if bad else 1
    s=rows[a0-1:]; print(f"m={m:.2f}: conditions hold from a={a0} (L={a0+2}) to 60; there min|F| {min(r[2] for r in s):.2e}, largest phase step {max(r[3] for r in s):.2f}, min|F| at y=0 {min(r[4] for r in s):.2e}; failing a: "+"; ".join(f"a={r[0]} zeros {r[1]} min {r[2]:.1e} (iii) {r[5]}" for r,o in zip(rows,ok) if not o),flush=True)
for m in map(float,sys.argv[1].split(",")): run(m,1200,300)
