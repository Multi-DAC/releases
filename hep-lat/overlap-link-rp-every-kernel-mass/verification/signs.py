"""Formula (11) with the signs of b, tested on the full 2D matrix built here from the definition in Section 2. An earlier version of the paper left the signs out; it is run beside the correct formula as a control that must fail:
 (G) for ANY u, v:  det X = prod B_eta(u)B_eta(v) e^{i sum Phi} det(1 + R_g^-1 P(v) R_a^-1 P(u)^T), P = diag_eta prod_t S(u_t+eta)/b(u_t+eta)   (signs kept)
 (11) if T_eta(u)=T, T_eta(v)=T' and sgn B_eta(u)=sgn B_eta(v): det X = prod BB prod_j (tr(T^T T') + 2 cos th_j), e^{i th_j} the eigenvalues of W = R_g^-1 s R_a^-1 s, s = diag sgn B_eta.
Unsigned (11) = the same with cos Phi_x. It must fail on mixed signs; both must agree when all signs are equal."""
import numpy as np,sys
from scipy.optimize import least_squares
pi=np.pi; rng=np.random.default_rng(int(sys.argv[1])); g0=np.array([[0,1],[1,0]],complex); g1=np.array([[0,-1j],[1j,0]]); I=np.eye(2)
def X(u,v,al,ga,m):           # time index 0..2L-1 is t=1-L..L; u reflected on the first half; crossing links: t=0->1 (index L-1) and seam L->1-L
    L=len(u); Ns=len(al); n=2*L; ring=np.r_[u[::-1],v]; A=np.zeros((n,Ns,2,n,Ns,2),complex)
    for t in range(n):
        for x in range(Ns):
            A[t,x,:,t,x,:]+=(2-m)*I; U0=np.exp(1j*al[x]) if t==L-1 else (-np.exp(1j*ga[x]) if t==n-1 else 1); U1=np.exp(1j*ring[t]); tp=(t+1)%n; xp=(x+1)%Ns
            A[t,x,:,tp,x,:]-=.5*(I-g0)*U0; A[tp,x,:,t,x,:]-=.5*(I+g0)*np.conj(U0); A[t,x,:,t,xp,:]-=.5*(I-g1)*U1; A[t,xp,:,t,x,:]-=.5*(I+g1)*np.conj(U1)
    return A.reshape(2*n*Ns,2*n*Ns)
def S(a,m): b=2-m-np.cos(a); s=np.sin(a); return np.array([[1,-s],[-s,b*b+s*s]]),b
def P(u,m,eta,ab=False):
    o=[];B=[]
    for e in eta:
        M=np.eye(2); c=1.
        for a in u: s,b=S(a+e,m); M=s@M/(abs(b) if ab else b); c*=b
        o.append(M); B.append(c)
    return np.array(o),np.array(B)
def dets(u,v,al,ga,m):
    Ns=len(al); eta=2*pi*np.arange(Ns)/Ns; F=np.exp(1j*np.outer(np.arange(Ns),eta))/np.sqrt(Ns); D=lambda a,s:np.kron(F.conj().T@np.diag(np.exp(1j*s*a))@F,np.eye(2)); bl=lambda p:sum(np.kron(np.diag(np.eye(Ns)[i]),p[i]) for i in range(Ns))
    Pu,Bu=P(u,m,eta); Pv,Bv=P(v,m,eta); Ph=(al+ga).sum(); d=np.linalg.det(X(u,v,al,ga,m)); out=[]
    for s in (-1,1): out.append(np.prod(Bu*Bv)*np.exp(-1j*s*Ph)*np.linalg.det(np.eye(2*Ns)+D(ga,s)@bl(Pv)@D(al,s)@bl(Pu).transpose()))
    Tu,_=P(u,m,eta,1); Tv,_=P(v,m,eta,1); sg=np.sign(Bu); W=F.conj().T@np.diag(np.exp(-1j*ga))@F@np.diag(np.sign(Bv))@F.conj().T@np.diag(np.exp(-1j*al))@F@np.diag(sg); th=np.angle(np.linalg.eigvals(W)); tr=np.trace(Tu[0].T@Tv[0])
    return d,out[0],out[1],np.prod(Bu*Bv)*np.prod(tr+2*np.cos(th)),np.prod(Bu*Bv)*np.prod(tr+2*np.cos(al+ga)),sg,np.sign(Bv)
worst=[0,9.]
for k in range(40):
    Ns=int(rng.integers(1,5)); L=int(rng.integers(2,5)); m=rng.uniform(.1,1.9); d,a,b,*_=dets(rng.uniform(0,2*pi,L),rng.uniform(0,2*pi,L),rng.uniform(0,2*pi,Ns),rng.uniform(0,2*pi,Ns),m); worst[0]=max(worst[0],abs(a/d-1)); worst[1]=min(worst[1],abs(b/d-1) if Ns>2 else 9)
print('(G) 40 random fields, N_s 1..4, m in (0.1,1.9): largest relative error with R^-1 %.1e; with R in place of R^-1 (control) smallest error for N_s>2 %.1e'%tuple(worst))
def common(Ns,m,L):
    eta=2*pi*np.arange(Ns)/Ns
    for _ in range(300):
        r=least_squares(lambda w:np.r_[(lambda T:(T[1:]-T[0]).ravel())(P(w,m,eta,1)[0]),.02*(np.linalg.norm(P(w,m,eta,1)[0][0])-4)],2*pi*rng.random(L),max_nfev=80,ftol=1e-15,xtol=1e-15,gtol=1e-15); c=P(r.x,m,eta,1)[0]
        r=least_squares(lambda w:(lambda T:(T[1:]-T[0]).ravel())(P(w,m,eta,1)[0]),r.x,max_nfev=80,ftol=1e-15,xtol=1e-15,gtol=1e-15); c=P(r.x,m,eta,1)[0]
        if np.abs(c-c[0]).max()<1e-11 and 2<np.linalg.norm(c[0])<30: return r.x
for Ns,m,L in ((2,1.4,7),(2,1.7,8),(3,1.4,10),(3,1.6,11),(2,.7,7)):
    seen={}
    for _ in range(12):
        w=common(Ns,m,L)
        if w is None: continue
        sg=tuple(np.sign(P(w,m,2*pi*np.arange(Ns)/Ns)[1]).astype(int).tolist()); seen.setdefault(sg,[]).append(w)
        if sum(map(len,seen.values()))>=6: break
    for sg,ws in seen.items():
        e=[]
        for w in ws:
            for v in ws[:2]:
                for _ in range(4): d,a,b,new,old,su,sv=dets(w,v,rng.uniform(0,2*pi,Ns),rng.uniform(0,2*pi,Ns),m); e.append((abs(new/d-1),abs(old/d-1)))
        e=np.array(e); print('N_s %d m %.1f L %d signs %s, %d fields: (11) error max %.1e; unsigned (control) error median %.1e'%(Ns,m,L,sg,len(ws),e[:,0].max(),np.median(e[:,1])),flush=True)
