"""F2 spot-check: total k-derivative of m(q-k, k) at fixed q near the moving singular point p = -k.
Lemma B needs |d_k m(q-k,k)| <= C/|q| for |q| < |k|/4. Print |q| * |d/dk_0 m(q-k,k)| over |k| and |q|/|k|."""
import sys, numpy as np
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # the parent folder holds pit_kernel.py
import pit_kernel as pk
e0, e1 = (1.0 + 0j, 0j), (0j, 1.0 + 0j)
def m(P0, P1, k0, k1):
    P0, P1 = np.array([P0]), np.array([P1])
    return float(pk.q_density(P0, P1, k0, k1, a=e0)[0] + pk.q_density(P0, P1, k0, k1, a=e1)[0])
khat = np.array([0.8, 0.6]); qdir = np.array([np.cos(1.1), np.sin(1.1)])
for K in (1e-1, 1e-2, 1e-3):
    row = []
    for r in (1e-1, 1e-2, 1e-3):
        k = K * khat; q = r * K * qdir; h = 1e-3 * r * K
        f = lambda kk: m(q[0] - kk[0], q[1] - kk[1], kk[0], kk[1])
        d0 = (f(k + [h, 0]) - f(k - [h, 0])) / (2 * h)
        row.append(f"|q|/|k|={r:.0e}: |q|*dm={abs(d0) * r * K:.4f} m={f(k):+.3e}")
    print(f"|k|={K:.0e}  " + " | ".join(row))
