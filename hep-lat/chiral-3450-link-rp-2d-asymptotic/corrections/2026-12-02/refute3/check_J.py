"""Refute3: numerical checks of J4 (intermediate region, never checked) and J2 on the bubble b alone, both k
components, several directions. Prints max over samples of |k| |grad_k b(p,k)| (J4) and |q| |grad_k b(q-k,k)| (J2)."""
import sys, math, warnings, numpy as np
warnings.filterwarnings("ignore")
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # the parent folder holds pit_kernel.py
import pit_kernel as pk
e0, e1 = (1.0 + 0j, 0j), (0j, 1.0 + 0j)
def b(p0, p1, k0, k1):
    P0, P1 = np.array([p0]), np.array([p1])
    return float(pk.q_density(P0, P1, k0, k1, a=e0, parts=True)[1][0] + pk.q_density(P0, P1, k0, k1, a=e1, parts=True)[1][0])
def gradk(f, k, h):
    g0 = (f(k[0] + h, k[1]) - f(k[0] - h, k[1])) / (2 * h)
    g1 = (f(k[0], k[1] + h) - f(k[0], k[1] - h)) / (2 * h)
    return math.hypot(g0, g1)
rng = np.random.default_rng(3)
dirs = [rng.uniform(0, 2 * math.pi) for _ in range(6)]
print("J4: max |k| |grad_k b(p,k)| over |k|/8<=|p|<=2|k|, |p+k|>=|k|/8 (fixed p)")
for K in (1e-1, 1e-2, 1e-3):
    worst = 0.0; worstb = 0.0
    for th in dirs:
        k = K * np.array([math.cos(th), math.sin(th)])
        for r in (0.15, 0.4, 0.9, 1.5, 1.95):
            for ph in np.linspace(0, 2 * math.pi, 7)[:-1]:
                p = r * K * np.array([math.cos(ph), math.sin(ph)])
                if np.linalg.norm(p + k) < K / 8: continue
                f = lambda a0, a1: b(p[0], p[1], a0, a1)
                g = gradk(f, k, 1e-4 * K)
                worst = max(worst, K * g); worstb = max(worstb, abs(f(k[0], k[1])))
    print(f"  |k|={K:.0e}: max |k||grad_k b| = {worst:.4f}   max |b| = {worstb:.4f}")
print("J2: max |q| |grad_k b(q-k,k)| over |q|/|k| in 1e-1..1e-3, 6 k-dirs x 4 q-dirs")
for K in (1e-1, 1e-2, 1e-3):
    row = []
    for r in (1e-1, 1e-2, 1e-3):
        worst = 0.0
        for th in dirs:
            k = K * np.array([math.cos(th), math.sin(th)])
            for ph in (0.3, 1.9, 3.5, 5.0):
                q = r * K * np.array([math.cos(ph), math.sin(ph)])
                f = lambda a0, a1: b(q[0] - a0, q[1] - a1, a0, a1)
                worst = max(worst, r * K * gradk(f, k, 1e-3 * r * K))
        row.append(f"r={r:.0e}: {worst:.4f}")
    print(f"  |k|={K:.0e}: " + "  ".join(row))
