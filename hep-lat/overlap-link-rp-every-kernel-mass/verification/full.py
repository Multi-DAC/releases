"""The overlap determinant on 2L x 1 from the definitions (full 4L x 4L matrix, all gamma matrices). Shared by the checks here."""
import numpy as np
s1=np.array([[0,1],[1,0]],complex); s2=np.array([[0,-1j],[1j,0]]); I2=np.eye(2)
def X(ring,Phi,m):
    """ring: angles of the space links in time order (length N); Phi: holonomy, spread evenly over the N time links"""
    N=len(ring); A=np.zeros((2*N,2*N),complex); h=np.exp(1j*Phi/N)
    for t in range(N):
        U=np.exp(1j*ring[t])
        A[2*t:2*t+2,2*t:2*t+2]+=(2-m)*I2-0.5*((I2-s2)*U+(I2+s2)*np.conj(U))
        n=(t+1)%N
        A[2*t:2*t+2,2*n:2*n+2]+=-0.5*(I2-s1)*h
        A[2*n:2*n+2,2*t:2*t+2]+=-0.5*(I2+s1)*np.conj(h)
    return A
def detD(ring,Phi,m):
    U,s,Vh=np.linalg.svd(X(ring,Phi,m)); return np.linalg.det((np.eye(len(s))+U@Vh)/2).real, s[-1]
def ring(u,v): return list(u[::-1])+list(v)          # theta(t)=1-t: t=1-L..0 carries u_L..u_1, t=1..L carries v
def K(u,v,m,n=64,Nf=1):
    return np.mean([detD(ring(u,v),2*np.pi*(j+.5)/n,m)[0]**Nf for j in range(n)])
