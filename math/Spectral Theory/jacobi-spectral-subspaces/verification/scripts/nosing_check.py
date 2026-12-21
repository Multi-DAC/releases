# Prediction, written before the run: at REAL lambda in (-2,2), for U(n)=beta/(1+n/X)^2 (class L(1), complex beta allowed here),
# D(beta) = c(theta=0) - c(theta=pi), c = int F_theta(s) ds from the equation on rays, vanishes exactly where B(beta)=0
# (phi = A psi^+, the incoming wave).  B comes from the recurrence, D from an ODE in s; they share no code.
# I first expected, as a control, that D does not vanish where A=0 (phi = B psi^-). That was wrong: at real lambda D(conj beta) = conj D(beta),
# and conj swaps psi^+ and psi^-. So D vanishes exactly at the zeros of w = -2 pi i A B W, and the last line of each case shows it.
import numpy as np, time
def D(beta,lam,X,h=0.01,s0=-18.0,s1=30.0):
    beta=np.atleast_1d(np.asarray(beta,complex)); out=[]
    for sg in (1,-1):
        f0=sg*np.exp(s0)*np.ones(beta.shape,complex); y=np.array([X/(X+1)*f0,(X/(X+1))**2*f0,f0])
        def rhs(s,y):
            F=(1-beta*y[1])/(sg*2*np.cosh(s)-lam); return np.array([X*(F-y[0]),X*(y[0]-y[1]),F])
        s=s0
        for _ in range(int(round((s1-s0)/h))):
            k1=rhs(s,y);k2=rhs(s+h/2,y+h/2*k1);k3=rhs(s+h/2,y+h/2*k2);k4=rhs(s+h,y+h*k3); y=y+h/6*(k1+2*k2+2*k3+k4); s+=h
        out.append(y[2])
    return out[0]-out[1]
def AB(beta,lam,X,nmax):
    beta=np.atleast_1d(np.asarray(beta,complex)); U=lambda n: beta/(1+n/X)**2; r=[]
    k=np.arccos(lam/2)
    for s in (1,-1):
        def R(n):
            b=lam-U(n); q=np.sqrt(b*b-4+0j); c=np.array([(b+q)/2,(b-q)/2]); t=np.exp(1j*s*k)
            return np.where(abs(c[0]-t)<abs(c[1]-t),c[0],c[1])
        a,b=R(nmax),R(nmax+1); x=b+b*b*(b-a)/(1-b*b)
        for m in range(nmax,1,-1): x=1/(lam-U(m)-x)
        r.append(x)
    W=r[0]-r[1]; A=(lam-U(1)-r[1])/W; return A,1-A,W
def root(f,b0):
    b=np.array([b0],complex); 
    for _ in range(30):
        e=1e-5; v=f(np.array([b[0],b[0]+e,b[0]-e])); d=v[0]/((v[1]-v[2])/(2*e)); b=b-d
        if abs(d)<1e-12 or abs(b[0])>60: break
    return b[0]
if __name__=='__main__':
    t=time.time()
    for lam in (0.7,-0.4): k=np.arccos(lam/2); print('free D sin k/pi',D(0,lam,2.)[0]*np.sin(k)/np.pi,flush=True)
    for lam,X in ((0.7,2.0),(-1.1,1.5)):
        g=(np.linspace(-12,12,33)[:,None]+1j*np.linspace(-12,12,33)[None,:]).ravel()
        v=abs(D(g,lam,X,h=0.03)); i=np.argsort(v)[:3]; seen=[]
        print('lam',lam,'X',X,'smallest |D| on grid',v[i].round(4),g[i],'%.0fs'%(time.time()-t),flush=True)
        b=root(lambda b:D(b,lam,X),g[i[0]]); print('  zero of D: beta =',b,' |D| =',abs(D(b,lam,X)[0]))
        for nm in (5000,20000): A,B,W=AB(b,lam,X,nm); print('   nmax',nm,'|B| = %.2e  |A| = %.4f'%(abs(B[0]),abs(A[0])))
        for db in (.1,-.1j): A,B,W=AB(b+db,lam,X,5000); d=D(b+db,lam,X)[0]; print('   moved',db,'|B| = %.4f |D| = %.4f'%(abs(B[0]),abs(d)))
        # control: a zero of A  (conjugate beta: phi real-analytic, conj swaps psi^+ and psi^-)
        A,B,W=AB(np.conj(b),lam,X,20000); print('  conj(beta): |A| = %.2e |B| = %.4f |D| = %.4f'%(abs(A[0]),abs(B[0]),abs(D(np.conj(b),lam,X)[0])),'%.0fs'%(time.time()-t),flush=True)
