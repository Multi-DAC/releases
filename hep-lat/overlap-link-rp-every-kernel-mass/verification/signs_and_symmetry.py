# Three points of Section 5, on full matrices: (1) the sign and eta-independence in Step 4 of the proof of Theorem 6; (2) G X_m[U1,U0] G = -X_{4-m}[-U1,U0]; (3) free-field zero modes for 2<m<4, with a boundary phase in space.
import numpy as np
rng=np.random.default_rng(1221); s1=np.array([[0,1],[1,0]],complex); s2=np.array([[0,-1j],[1j,0]]); s3=np.diag([1.,-1]).astype(complex); I2=np.eye(2)
br=lambda w,v: np.conj(w[0])*v[1]-np.conj(w[1])*v[0]
# (1) one space site, components phi,chi of Section 3 Step 1
def Tm(al,k): b=k-np.cos(al); s=np.sin(al); return np.array([[1,s],[s,b*b+s*s]])/b
def Yop(al,k,Phi):
    n=len(al); X=np.zeros((2*n,2*n),complex); z=-np.exp(1j*Phi)
    for t in range(n):
        b=k-np.cos(al[t]); s=np.sin(al[t]); X[t,t]+=b; X[t,n+t]-=s; X[t,(t-1)%n]-=np.conj(z) if t==0 else 1; X[n+t,n+t]+=b; X[n+t,t]+=s; X[n+t,n+(t+1)%n]-=z if t==n-1 else 1
    P=np.zeros((2*n,2*n)); P[:n,n:]=np.eye(n); P[n:,:n]=np.eye(n); return P@X, X
worst=0; herm=0; cnt=0; ctl=0
while cnt<300:
    L=int(rng.integers(2,5)); n=2*L; k=rng.uniform(-1.9,1.9); al=rng.uniform(-np.pi,np.pi,n); v=np.r_[rng.normal(size=L),np.zeros(L)]
    if min(abs(k-np.cos(al)))<.15: continue
    M=np.eye(2)
    for a in al: M=Tm(a,k)@M
    if abs(np.trace(M))>1.95: continue
    Phi=np.arccos(-np.trace(M)/2); Y,X=Yop(al,k,Phi); herm=max(herm,abs(Y-Y.conj().T).max()); e,W=np.linalg.eigh(Y); i=abs(e).argmin(); psi=W[:,i]
    assert abs(e[i])<1e-9
    h=1e-5; dY=(Yop(al+h*v,k,Phi)[0]-Yop(al-h*v,k,Phi)[0])/(2*h); lhs=(psi.conj()@dY@psi).real
    def P(x):
        M=np.eye(2)
        for a in (al+x*v)[:L]: M=Tm(a,k)@M
        return M
    w1=np.array([psi[L-1],psi[n+L]]); rhs=br(w1,(P(h)-P(-h))/(2*h)@np.linalg.inv(P(0))@w1).real; worst=max(worst,abs(lhs-rhs)/(abs(lhs)+1e-3)); ctl+=abs(lhs+rhs)/(abs(lhs)+1e-3)<1e-3; cnt+=1
print('(1) <psi,dY psi> = [w1, dP P^-1 w1]: %d random fields, worst relative difference %.1e; Hermitian to %.0e; opposite sign fits %d times'%(cnt,worst,herm,ctl))
J=np.array([[0,-1],[1,0.]]); D0=np.diag([1.,-1]); T0=np.diag([np.e,1/np.e]); R=lambda t: np.cos(t)*np.eye(2)+np.sin(t)*J
d=max(abs(D0@(R(np.pi*t)@T0).T@D0-T0@R(np.pi*t)).max() for t in rng.uniform(0,1,50)); g=0
for _ in range(1000):
    w=rng.normal(size=2)+1j*rng.normal(size=2); y=np.linalg.inv(T0)@w; g=max(g,abs(br(w,np.pi*T0@J@np.linalg.inv(T0)@w)-np.pi*(abs(y)**2).sum()))
print('(1) D0 T(tau)^T D0 = T0 R(pi tau) to %.0e ; [w, dP P^-1 w] = +pi|y|^2 to %.0e'%(d,g))
# (2),(3) full lattice, gamma_0=s1, gamma_1=s2, gamma_5=s3, antiperiodic in time
def Xfull(m,U1,U0,phase=0.):
    n,N=U0.shape; idx=lambda t,x:2*((t%n)*N+x%N); X=np.zeros((2*n*N,2*n*N),complex)
    for t in range(n):
        for x in range(N):
            i=idx(t,x); X[i:i+2,i:i+2]+=(2-m)*I2
            u=U0[t,x]*(-1 if t==n-1 else 1); j=idx(t+1,x); X[i:i+2,j:j+2]-=.5*(I2-s1)*u; X[j:j+2,i:i+2]-=.5*(I2+s1)*np.conj(u)
            u=U1[t,x]*(np.exp(1j*phase) if x==N-1 else 1); j=idx(t,x+1); X[i:i+2,j:j+2]-=.5*(I2-s2)*u; X[j:j+2,i:i+2]-=.5*(I2+s2)*np.conj(u)
    return X
w=0; c=1e9; tr=0; dd=0
for _ in range(40):
    L=int(rng.integers(2,4)); N=int(rng.integers(1,4)); m=rng.uniform(2,4); U1,U0=[np.exp(1j*rng.uniform(-np.pi,np.pi,(2*L,N))) for _ in 'ab']; G=np.kron(np.diag((-1.)**np.arange(2*L)),np.eye(2*N)); g5=np.kron(np.eye(2*L*N),s3)
    X=Xfull(m,U1,U0); X2=Xfull(4-m,-U1,U0); w=max(w,abs(G@X@G+X2).max()); c=min(c,abs(G@X@G+Xfull(4-m,U1,U0)).max())
    e,V=np.linalg.eigh(g5@X); e2,V2=np.linalg.eigh(g5@X2); tr=max(tr,abs(np.sign(e).sum()+np.sign(e2).sum())); dd=max(dd,abs(np.linalg.det(X)/np.linalg.det(X2)-1))
print('(2) G X_m[U1,U0] G + X_{4-m}[-U1,U0]: %.0e (control, U1 not flipped: at least %.2f); tr sgn Y sum %.0f; det X ratio-1 %.0e'%(w,c,tr,dd))
for m in (2.3,3.,3.7):
    for N in (1,2,3,4):
        out=[]
        for ph in (0.,1.,np.pi):
            for Phi in (0.,np.pi):
                U0=np.ones((6,N),complex); U0[-1]*=np.exp(1j*Phi); X=Xfull(m,np.ones((6,N),complex),U0,ph); u,s,vh=np.linalg.svd(X); out.append(int((abs(np.linalg.eigvals(u@vh)+1)<1e-7).sum()))
        print('(3) m=%.1f N_s=%d zero modes of D, free field: phase 0: Phi=0 %d, Phi=pi %d | phase 1: %d, %d | phase pi: %d, %d'%(m,N,*out))
