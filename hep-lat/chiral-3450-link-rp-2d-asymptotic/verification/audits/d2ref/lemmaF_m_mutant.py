"""Lemma F at m != 0 (large Villain angles), own code: B[Theta] Z_0[hhat] vs e^{S_Sch} Zflat[hbar]."""
import numpy as np
L = 4; Lt = Lx = L; kappa = 25/(2*np.pi); alpha0 = np.pi/Lx
q = np.array([3., 4., 5.])
pts = np.array([(a, b, (3*a+4*b)//5) for a in range(-40, 41) for b in range(-40, 41) if (3*a+4*b) % 5 == 0 and abs((3*a+4*b)//5) <= 40], float)
def lap(Lt, Lx):
    n = Lt*Lx; D = np.zeros((n, n))
    for t in range(Lt):
        for x in range(Lx):
            i = t*Lx+x
            for (dt, dx) in [(1,0),(-1,0),(0,1),(0,-1)]:
                D[i, ((t+dt)%Lt)*Lx+(x+dx)%Lx] -= 1
            D[i, i] += 4
    return D
A = np.linalg.pinv(lap(Lt, Lx))
P = np.eye(Lt*Lx)
for t in range(Lt):
    P[t*Lx:(t+1)*Lx, t*Lx:(t+1)*Lx] -= 1.0/Lx
G = A  # MUTANT: P omitted
def logZ(vecs, a):  # log sum_n exp(-a * sum_rows |n + v_row|^2), vecs: rows x 3
    e = np.array([-a*((pts + v)**2).sum(1) for v in vecs]).sum(0)
    mx = e.max(); return mx + np.log(np.exp(e - mx).sum())
rng = np.random.default_rng(7)
Xrows = [Lt//2 - 1, Lt - 1]
worst = 0
for trial in range(6):
    th = rng.uniform(-np.pi, np.pi, (Lt, Lx))
    m = np.zeros((Lt, Lx))
    for r in Xrows: m[r] = rng.integers(-2, 3, Lx)
    Th = th + 2*np.pi*m
    Th[Xrows[1], 0] -= Th.sum()   # enforce Q_V = 0 exactly (absorbing into one X plaquette)
    h0 = rng.uniform(-np.pi, np.pi)
    hh = np.zeros(Lt); hh[0] = h0
    for t in range(Lt-1): hh[t+1] = hh[t] + Th[t].sum()
    v = Th.ravel()
    lhs = -kappa * v @ G @ v + logZ(q[None, :]*hh[:, None]/(2*np.pi), alpha0)
    hbar = hh.mean()
    rhs = -kappa * v @ A @ v + logZ([q*hbar/(2*np.pi)], np.pi*Lt/Lx)
    worst = max(worst, abs(lhs - rhs))
    print(f"  trial {trial}: max|Theta|={np.abs(Th).max():.2f}  log LHS={lhs:.10f}  log RHS={rhs:.10f}  diff={lhs-rhs:.1e}")
print("worst |diff| =", worst)
