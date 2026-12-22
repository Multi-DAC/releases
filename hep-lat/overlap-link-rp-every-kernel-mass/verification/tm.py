"""One space site, 2L time sites: det(D_W - m) through 2x2 matrices S(a) = [[1,-s],[-s,b^2+s^2]], b = 2-m-cos a, s = sin a. Written from the paper's section 2, nothing imported from our earlier code.
Claim 1: det X[theta u, Phi, v] = <M(u), M(v)> + 2 cos(Phi') prod b(u) prod b(v), with M(u) = S(u_L)...S(u_1), <,> the sum over entries.
Claim 2: the overlap index is odd exactly where that is negative, and det D_ov = 0 there."""
import numpy as np
rng = np.random.default_rng(1220)
g0 = np.array([[0,1],[1,0]],complex); g1 = np.array([[0,-1j],[1j,0]]); g5 = np.diag([1.,-1.]); I2 = np.eye(2)
def X(al, Phi, m):
    T = len(al); A = np.zeros((2*T,2*T),complex); ph = np.exp(1j*Phi/T)
    for t in range(T):
        A[2*t:2*t+2,2*t:2*t+2] += (2-m)*I2 - .5*((I2-g1)*np.exp(1j*al[t]) + (I2+g1)*np.exp(-1j*al[t]))
        n = (t+1)%T; s = -1 if n == 0 else 1
        A[2*t:2*t+2,2*n:2*n+2] -= s*.5*(I2-g0)*ph; A[2*n:2*n+2,2*t:2*t+2] -= s*.5*(I2+g0)*np.conj(ph)
    return A
def Dov(A):
    U,s,V = np.linalg.svd(A); return .5*(np.eye(len(A))+U@V), s[-1]
def S(a,m):
    b = 2-m-np.cos(a); s = np.sin(a); return np.array([[1,-s],[-s,b*b+s*s]]), b
def M(u,m):
    P = np.eye(2); p = 1.
    for a in u: Q,b = S(a,m); P = Q@P; p *= b
    return P,p
def field(u,v): return np.concatenate([u[::-1], v])     # sites -L+1..L: theta u then v
def detX(u,v,Phi,m):
    A,a = M(u,m); B,b = M(v,m); return (A*B).sum() + 2*np.cos(Phi)*a*b
if __name__ == "__main__":
    worst = 0; odd = 0; bad = 0; n = 0; big = 0
    for _ in range(3000):
        L = int(rng.integers(1,6)); m = rng.uniform(0,2); Phi = rng.uniform(0,2*np.pi); u,v = rng.uniform(-np.pi,np.pi,(2,L))
        if rng.random()<.5: v = np.sort(v); u = -v+rng.normal(0,.2,L)
        A = X(field(u,v),Phi,m); d = np.linalg.det(A); f = detX(u,v,Phi,m); worst = max(worst, abs(d-f)/max(1,abs(d)))
        D,smin = Dov(A)
        if smin < 1e-6: continue
        h = np.linalg.eigvalsh(np.kron(np.eye(2*L),g5)@A); idx = round(-(np.sign(h).sum())/2); n += 1
        odd += idx%2; big = max(big,abs(idx)); bad += (idx%2==1) != (f<0); dd = np.linalg.det(D)
        if idx and abs(dd)>1e-10: print("index but det",idx,dd)
        if dd.real < -1e-10 or abs(dd.imag)>1e-10: print("det D negative",dd)
    print(f"claim 1: worst relative error {worst:.1e}; claim 2: {n} fields, {odd} odd, largest |index| {big}, {bad} disagree")
