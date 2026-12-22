"""Half fields with the same transfer matrix at every space momentum (Section 5, "A check in floating point"). T_eta(w) = M_eta/B_eta in SL2(R), M_eta = S(w_L+eta)...S(w_1+eta), eta = 2 pi j/Ns, S(al)=[[1,-s],[-s,b^2+s^2]], b=2-m-cos al.
Tested: (a) if T_eta(w)=T for all eta, det X of the pair (w,w) is prod B^2 * prod_x (|T|^2 + 2cos(Phi_x)) > 0 for all crossing links (formula (11), signs of b equal);
(b) along a path of such w on which T turns from the left by about pi, the end pair has (1/2) tr sgn Y = +-Ns for all crossing links.
Finds w0 by least squares, follows the constraint set by projected steps + Newton. Lifted angle: each S is positive definite, so each factor turns a vector by less than 90 degrees. The time limits are wall-clock.
Arguments: Ns m L seed. This version refuses a step on which a link passes a zero of b(.+eta), as the proof requires (links in the set J)."""
import numpy as np, sys, time
from scipy.optimize import least_squares
pi=np.pi; Ns=int(sys.argv[1]); m=float(sys.argv[2]); L=int(sys.argv[3]); seed=int(sys.argv[4]); rng=np.random.default_rng(seed); eta=2*pi*np.arange(Ns)/Ns; t0=time.time()
def Sb(al):
    b=2-m-np.cos(al); s=np.sin(al); return np.array([[1,-s],[-s,b*b+s*s]]),b
def Ts(w):
    o=[]
    for e in eta:
        M=np.eye(2)
        for a in w: S,b=Sb(a+e); M=S@M/b
        o.append(M)
    return np.array(o)
def lift(w,x0=np.array([1.,.3])):
    o=[]
    for e in eta:
        x=x0/np.linalg.norm(x0); A=0
        for a in w: y=Sb(a+e)[0]@x; A+=np.arctan2(x[0]*y[1]-x[1]*y[0],x@y); x=y/np.linalg.norm(y)
        o.append(A)
    return np.array(o)
def con(w):
    T=Ts(w); return (T[1:]-T[0]).reshape(-1)
def jac(f,w,h=1e-6): return np.array([(f(w+h*e)-f(w-h*e))/(2*h) for e in np.eye(len(w))]).T
k_=2-m; Zb=np.mod([q*np.arccos(k_)-e for e in eta for q in (1,-1)],2*pi) if abs(k_)<=1 else np.array([])
def hop(a,b):   # does a link pass a zero of b(w+eta) between a and b?
    lo,hi=np.minimum(a,b),np.maximum(a,b); return any((np.floor((hi-x)/(2*pi))!=np.floor((lo-x)/(2*pi))).any() for x in Zb)
def newton(w):
    for _ in range(12):
        c=con(w)
        if np.abs(c).max()<1e-11: return w,True
        w=w-np.linalg.lstsq(jac(con,w),c,rcond=1e-9)[0]
    return w,np.abs(con(w)).max()<1e-9
best=None
for k in range(400):
    r=least_squares(lambda w:np.r_[con(w),.02*(np.linalg.norm(Ts(w)[0])-4)],2*pi*rng.random(L),max_nfev=60)
    w,ok=newton(r.x)
    if ok:
        T=Ts(w); A=lift(w); n=np.linalg.norm(T[0])
        if 2.5<n<(9 if len(Zb) else 30) and np.ptp(A)<1e-6: best=w; break
    if time.time()-t0>25: break
if best is None: print('no start found'); sys.exit()
w0=best.copy(); print('Ns %d m %.2f L %d: start |T|^2 %.2f, lifted angles equal to %.0e, constraint %.0e (%.0f s)'%(Ns,m,L,n*n,np.ptp(lift(w0)),np.abs(con(w0)).max(),time.time()-t0),flush=True)
for sgn in (1,-1):
    w=w0.copy(); P=[w0]; mn=n*n; step=.08; A0=lift(w0)[0]; ok=False; v0=None
    while time.time()-t0<(28 if sgn==1 else 55):
        J=jac(con,w); g=jac(lambda z:lift(z)[:1],w)[0]*sgn; gn=2*jac(lambda z:np.array([np.linalg.norm(Ts(z)[0])]),w)[0]; nT=np.linalg.norm(Ts(w)[0]); 
        d=g/np.linalg.norm(g)+(.6*gn/np.linalg.norm(gn) if nT<2.2 else (-.6*gn/np.linalg.norm(gn) if nT>12 else 0)); Q=np.linalg.svd(J)[2]; rk=np.linalg.matrix_rank(J,tol=1e-7); d=Q[rk:].T@(Q[rk:]@d)
        if v0 is not None: d=d/np.linalg.norm(d)+.5*v0
        v0=d/np.linalg.norm(d); z,good=newton(w+step*v0)
        if not good or np.linalg.norm(z-w)>3*step or hop(w,z): step/=2; v0=None; 
        else:
            w=z; step=min(step*1.3,.1); P.append(w); mn=min(mn,np.linalg.norm(Ts(w)[0])**2)
        if step<1e-5: break
        X=Ts(w)[0].T@Ts(w0)[0]; 
        if abs(lift(w)[0]-A0)>pi*.98 and np.trace(X)<-3: ok=True; break
    print('  direction %+d: %s, turned %.1f deg in %d points, smallest |T|^2 on the path %.3f (must be > 2), tr(T1^T T0) %.2f (%.0f s)'%(sgn,'OK' if ok else 'stopped',np.degrees(lift(w)[0]-A0),len(P),mn,np.trace(Ts(w)[0].T@Ts(w0)[0]),time.time()-t0),flush=True)
    if ok: np.save('guarded_%d_%g_%d_%d.npy'%(Ns,m,L,seed),np.array(P)); break
if ok:
    from index2 import idx,crossing; from scan2 import detX
    P=np.array(P); c=crossing(1500,Ns,rng); ix,g=idx(P[-1],P[0],c,m,Ns); print('  index of the pair over 1500 crossing links:',np.unique(ix,return_counts=True),'smallest |eig| %.1e'%g.min()); mi=[]; er=0
    for w in P[::max(1,len(P)//25)]:
        c=crossing(60,Ns,rng); ix,g=idx(w,w,c,m,Ns); T=Ts(w)[0]; Bs=np.prod([Sb(a+e)[1] for e in eta for a in w]); pred=Bs**2*np.prod((T**2).sum()+2*np.cos(c.sum(1)),axis=1); from index2 import Hop; dt=np.linalg.det(Hop(w,w,c,m,Ns)).real; mi.append(np.unique(ix).tolist()); er=max(er,np.abs(np.abs(dt)/pred-1).max())
    print('  diagonal along the path: index values',sorted(set(sum(mi,[]))),'; |det X| / prod_x formula - 1: largest %.1e'%er)
