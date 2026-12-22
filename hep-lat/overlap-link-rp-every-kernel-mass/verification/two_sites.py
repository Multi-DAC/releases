"""Theorem 5 for every L >= 3 (N_s = 2, m = 1, beta -> infinity): full 2L x 2 operator at crossing links independent of x, and the product over momenta."""
import numpy as np
from math import comb
from section5 import detD, ring, one, logr
from paper_check_a import a
pi=np.pi
def full(u,v,n=48):
    al=np.repeat(ring(u,v)[:,None],2,1); N=len(al); U0=np.zeros((n,N,2)); U0[:,-1,:]=(2*pi*(np.arange(n)+.5)/n)[:,None]; return detD(al,U0,1.)
def R(u,v,Nf):
    q=[full(x,y) for x,y in ((u,v),(u,u),(v,v))]; m=[np.mean(z[0]**Nf) for z in q]; return m[0]**2/(m[1]*m[2]), min(z[1] for z in q)
for L in (3,4):
    u=[pi]+[0]*(L-2)+[pi]; v=[pi]*L
    for Nf in (1,2): r,s=R(u,v,Nf); print(f"L={L} Nf={Nf}: r_inf {r:.5f}  floor {comb(4*Nf,2*Nf)/comb(2*Nf,Nf)*(a[L+2]**4/(4**(2*L)*a[2]**4))**Nf:.5f}  gap {s:.4f}")
for L in (5,6,7,8):
    u=[pi,pi]+[0]*(L-3)+[pi]; v=[pi]*3+[0]*(L-4)+[pi]
    for Nf in (1,2): r,s=R(u,v,Nf); print(f"L={L} Nf={Nf}: r_inf {r:.8f}  formula {(a[5]**2/(a[4]*a[6]))**(2*Nf):.8f}  gap {s:.4f}")
