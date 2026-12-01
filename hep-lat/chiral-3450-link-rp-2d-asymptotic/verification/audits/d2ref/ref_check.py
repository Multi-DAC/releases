"""Hostile checks on D2-PROOF.md (refuter, 2026-11-28)."""
import numpy as np
from math import erfc, sqrt, pi, exp, log
from scipy.special import erfc as serfc
c = 0.77571
kappa = 25/(2*pi)

def lapinv(L):
    k = 2*np.pi*np.arange(L)/L
    lam = (4*np.sin(k[:,None]/2)**2 + 4*np.sin(k[None,:]/2)**2).ravel()
    # A = (-Delta)^+ as an L^2 x L^2 matrix via Fourier
    idx = np.arange(L)
    X0, X1 = np.meshgrid(idx, idx, indexing="ij")
    pos = np.stack([X0.ravel(), X1.ravel()], 1)
    K0, K1 = np.meshgrid(k, k, indexing="ij")
    ks = np.stack([K0.ravel(), K1.ravel()], 1)
    inv = np.where(lam > 1e-12, 1/np.where(lam>1e-12, lam, 1), 0.0)
    ph = np.exp(1j*pos @ ks.T)  # L^2 x L^2
    A = (ph * inv[None,:]) @ ph.conj().T / L**2
    return A.real

print("[A] trace identity tr(A M0 M0^T) = 2 tr A, and A1 = 0")
for L in [3,4,6]:
    A = lapinv(L); n = L*L; ps = 0
    M0 = np.zeros((n, n-1)); others = [i for i in range(n) if i != ps]
    for j,i in enumerate(others): M0[i,j] = 1; M0[ps,j] = -1
    print(f"  L={L} tr(A M0 M0^T)={np.trace(A@M0@M0.T):.10f}  2trA={2*np.trace(A):.10f}  |A1|={np.abs(A.sum(1)).max():.1e}")

print("[B] pair bound: sup over R' of exact E[1{|T|>=pi} g(T+R')] vs e^{-b pi^2/2}/sqrt2 and vs trivial P(|T|>=pi)")
for b in [0.5, 2.0, 14.0, 62.4]:
    Rs = np.linspace(-12, 12, 4801)
    G = sqrt(2*pi/b)
    # exact: (1/G) e^{-b R'^2/4} * sqrt(pi/b) * [Phibar(sqrt(2b)(pi+a)) + Phibar(sqrt(2b)(pi-a))], a=R'/2
    a = Rs/2
    Phib = lambda x: 0.5*serfc(x/np.sqrt(2))
    ex = (1/G)*np.exp(-b*Rs**2/4)*np.sqrt(pi/b)*(Phib(np.sqrt(2*b)*(pi+a)) + Phib(np.sqrt(2*b)*(pi-a)))
    bound = exp(-b*pi**2/2)/sqrt(2)
    triv = erfc(pi*sqrt(b/2))
    print(f"  b={b:5.1f} sup_R' exact={ex.max():.4e} at R'={Rs[ex.argmax()]:+.3f}  pair bound={bound:.4e}  trivial P(|T|>=pi)={triv:.4e}  trivial<=pair: {triv<=bound}")

print("[C] hypothesis (b) at the logged points")
for el in [1.0, 0.3, 0.08]:
    for L in [8,16,32,64]:
        bp = L**2/el**2 - 2*c
        print(f"  el={el} L={L} (2L-1) erfc = {(2*L-1)*serfc(pi*sqrt(bp/2)):.3e}")

print("[D] small-L sanity of (a): L=4..7, el=1")
for L in [3,4,5,6,7]:
    beta = L**2; bp = beta - 2*c
    t = np.linspace(-pi, pi, 400001); w = np.exp(beta*(np.cos(t)-1)+c*t**2)
    voff = np.trapezoid(t**2*w, t)/np.trapezoid(w, t)
    sR2 = (L**2-2*L)*voff + (2*L-1)/bp
    print(f"  L={L} beta={beta} 2 sigma_R={2*sqrt(sR2):.3f}  (b)={(2*L-1)*serfc(pi*sqrt(bp/2)):.2e}")

print("[E] MC of the Step-3 ingredients under P at L=8, el=1: P(E), M vs 2 vmax trA, and true N0 vs the lower bound")
rng = np.random.default_rng(1)
L = 8; beta = L**2; bp = beta - 2*c
t = np.linspace(-pi, pi, 200001); w = np.exp(beta*(np.cos(t)-1)+c*t**2); cdf = np.cumsum(w); cdf /= cdf[-1]
voff = np.trapezoid(t**2*w, t)/np.trapezoid(w, t)
A = lapinv(L); n = L*L
Xset = list(range(0, L)) + list(range(L*(L//2), L*(L//2)+L))  # any 2L plaquettes; geometry unused by the proof
ps = Xset[0]; Xfree = Xset[1:]; off = [i for i in range(n) if i not in Xset]
S = 200000
Th = np.zeros((S, n))
Th[:, off] = np.interp(rng.random((S, len(off))), cdf, t)
Th[:, Xfree] = rng.normal(0, 1/sqrt(bp), (S, len(Xfree)))
R = Th.sum(1) - Th[:, ps]
Th[:, ps] = -R
Q = np.einsum('si,ij,sj->s', Th, A, Th)
M = Q.mean(); trA = np.trace(A); vmax = max(voff, 1/bp)
sR2 = (n-2*L)*voff + (2*L-1)/bp; r = 2*sqrt(sR2)
m0 = (np.abs(Th[:, Xfree]) < pi).all(1) & (np.abs(R) < pi)
Ev = (np.abs(R) <= r) & (Q <= 4*M) & (np.abs(Th[:, Xfree]) < pi).all(1)
wt = np.exp(-bp*R**2/2 - kappa*Q)
print(f"  Var R emp={R.var():.4f} sigma_R^2={sR2:.4f};  M emp={M:.4f}  2 vmax trA={2*vmax*trA:.4f}")
print(f"  P(E) emp={Ev.mean():.4f} (claimed >= 1/4);  P(m=0)={m0.mean():.6f}")
print(f"  E_P[1{{m=0}} g e^S] emp={np.mean(wt*m0):.4e}  vs proof's lower bound (1/4)exp(-2b'sR2-8k vmax trA)={0.25*exp(-2*bp*sR2-8*kappa*vmax*trA):.4e}")
print(f"  ln ratio (looseness of N0 bound) = {log(np.mean(wt*m0)) - log(0.25*exp(-2*bp*sR2-8*kappa*vmax*trA)):.1f}")
print("DONE")
