"""Every displayed formula of paper/main.tex, tested in the paper's own conventions (antiperiodic fermions, Phi = holonomy of the temporal links). Written from the paper's text, not from full.py."""
import numpy as np, sys
from math import comb
rng=np.random.default_rng(7)
g0=np.array([[0,1],[1,0]],complex); g1=np.array([[0,-1j],[1j,0]]); g5=np.diag([1,-1]).astype(complex); I=np.eye(2)
def Xmat(u,Phi,v,m,U0=None):
    L=len(u); N=2*L; al={t:(v[t-1] if t>=1 else u[-t]) for t in range(1-L,L+1)}      # link at t<=0 is u_{1-t}
    if U0 is None: U0=[Phi/N]*N
    M=np.zeros((2*N,2*N),complex); ix=lambda t:(t+L-1)%N
    for t in range(1-L,L+1):
        i=ix(t); a=al[t]; U1=np.exp(1j*a)
        M[2*i:2*i+2,2*i:2*i+2]+=(2-m)*I-.5*((I-g1)*U1+(I+g1)*np.conj(U1))
        j=ix(t+1); h=np.exp(1j*U0[i])*(-1 if t==L else 1)
        M[2*i:2*i+2,2*j:2*j+2]+=-.5*(I-g0)*h; M[2*j:2*j+2,2*i:2*i+2]+=-.5*(I+g0)*np.conj(h)
    return M
def Vof(X): a,s,b=np.linalg.svd(X); return a@b,s[-1]
def dD(u,Phi,v,m): V,s=Vof(Xmat(u,Phi,v,m)); return np.linalg.det((np.eye(len(V))+V)/2)
def S(al,m): b=2-m-np.cos(al); s=np.sin(al); return np.array([[1,-s],[-s,b*b+s*s]])
def Mm(u,m):
    M=np.eye(2)
    for x in u: M=S(x,m)@M
    return M
B=lambda u,m: np.prod([2-m-np.cos(x) for x in u])
w=lambda al,a,c:[0.]*a+[al]+[np.pi]*c
e5=e2=esym=ehol=0; nneg=0
for it in range(600):
    L=int(rng.integers(3,6)); m=rng.uniform(0,2); u=rng.uniform(-np.pi,np.pi,L); v=rng.uniform(-np.pi,np.pi,L); Phi=rng.uniform(0,2*np.pi)
    X=Xmat(u,Phi,v,m); d=np.linalg.det(X); f=np.trace(Mm(u,m).T@Mm(v,m))+2*np.cos(Phi)*B(u,m)*B(v,m)
    e5=max(e5,abs(d-f)/max(abs(np.trace(Mm(u,m).T@Mm(v,m))),abs(d)))
    q=dD(u,Phi,v,m); assert abs(q.imag)<1e-10 and -1e-10<q.real<1+1e-10
    if d.real<0: nneg+=1; e2=max(e2,abs(q))
    esym=max(esym,abs(q-dD(v,-Phi,u,m)))
    r=rng.uniform(0,2*np.pi,2*L); r[-1]+=Phi-r.sum(); V,_=Vof(Xmat(u,Phi,v,m,list(r))); ehol=max(ehol,abs(np.linalg.det((np.eye(4*L)+V)/2)-q))
    G5=np.kron(np.eye(2*L),g5); assert np.abs(G5@X@G5-X.conj().T).max()<1e-12
print(f"(5) worst rel err {e5:.1e}; Step 2: {nneg} fields with det X<0, largest |det D| {e2:.1e}; symmetry {esym:.1e}; only the holonomy matters {ehol:.1e}")
e8=ef=e6=0
for it in range(400):
    a,c=int(rng.integers(1,5)),int(rng.integers(0,4)); m=rng.uniform(0,2); al=rng.uniform(-np.pi,np.pi); k=2-m; x,y=(1-m)**(2*a),(3-m)**(2*c); b=k-np.cos(al); s=np.sin(al)
    M=Mm(w(al,a,c),m); T=np.array([[1,-s*x],[-s*y,(b*b+s*s)*x*y]]); e8=max(e8,np.abs(M-T).max()/np.abs(T).max())
    e6=max(e6,abs((M**2).sum()-2*np.linalg.det(M)-(M[0,0]-M[1,1])**2-(M[0,1]+M[1,0])**2)/(M**2).sum())
    f=1-x*x-y*y+(k*k+1)**2*x*x*y*y+2*k*k*x*y; A=np.trace(Mm(w(-np.pi/2,a,c),m).T@Mm(w(np.pi/2,a,c),m))+2*abs(B(w(np.pi/2,a,c),m)*B(w(-np.pi/2,a,c),m)); ef=max(ef,abs(A-f)/(1+y*y))
print(f"(8) {e8:.1e}; (6) {e6:.1e}; f = max over Phi {ef:.1e}")
# corollary 2: smallest a from (4), then (i),(ii) for that a and all larger up to +30
bad=0; Ls=[]
for m in np.linspace(.0005,1.9995,3999):
    p,q,k=(1-m)**2,(3-m)**2,2-m; bd=min(.2,4*k/13); a=1
    if p**a*q>=bd: a=max(1,int(np.floor(np.log(bd/q)/np.log(p)))+1)
    assert p**a*q<bd and (a==1 or p**(a-1)*q>=bd*(1-1e-9))
    for A in range(a,a+31):
        x=p**A; bad+= not (1-x*x-q*q+(k*k+1)**2*x*x*q*q+2*k*k*x*q<0 and p*x*q<1)
    Ls.append((m,a+2))
print("Corollary 2: violations",bad,"; L_0 from (4) at m =",{round(m,2):L for m,L in Ls if min(abs(m-z) for z in (.1,.3,.5,.7,1,1.3,1.5,1.9))<1e-4})
# free field: zero of det D only at Phi = pi
for L in (3,4):
    for m in (.3,1.,1.7): 
        q=[dD([0.]*L,2*np.pi*j/24,[0.]*L,m).real for j in range(24)]; assert abs(q[12])<1e-25 and min(q[:12]+q[13:])>1e-9
print("free field: det D = 0 at Phi = pi only (24 angles, L=3,4, three masses)")
# Lemma 3
def an(n):
    if n==0: return 1.
    C=np.zeros((n+1,n+1))
    for j in range(n+1):
        if j: C[j-1,j]=2
        C[j,j]=-1
    U,s,Vh=np.linalg.svd(C); V=U@Vh; T=V[:n,1:]; return np.linalg.det(np.eye(n)+T)
a=[an(n) for n in range(14)]; print("a_n",[round(x,10) for x in a[:7]])
e9=0;cnt=0
for it in range(500):
    L=int(rng.integers(3,7)); u=np.pi*rng.integers(0,2,L); v=np.pi*rng.integers(0,2,L); ring=list(u[::-1])+list(v)
    if min(ring)>0: continue
    k=ring.index(0); R=ring[k:]+ring[:k]+[0]; runs=[];c=0
    for x in R:
        if x>0:c+=1
        elif c: runs.append(c);c=0
    Phi=rng.uniform(0,2*np.pi); f=4.**(-2*L)*abs(1+np.exp(1j*Phi))**2*np.prod([a[n]**2 for n in runs]); q=dD(u,Phi,v,1.).real; e9=max(e9,abs(q-f)/(4.**(-2*L)*np.prod([a[n]**2 for n in runs]))); cnt+=1
print(f"(9) {cnt} rings: worst rel err {e9:.1e}")
print("2N choose N >= 2^N; 4N choose 2N >= (2N choose N)^2:",all(comb(2*n,n)>=2**n and comb(4*n,2*n)>=comb(2*n,n)**2 for n in range(1,60)))
