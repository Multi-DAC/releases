"""phi_0 piece of Lemma B: |p| * |d/dk m(p, k)| at fixed p with |p| << |k| (tadpole + bubble, trace)."""
import sys, numpy as np
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # the parent folder holds pit_kernel.py
import pit_kernel as pk
e0, e1 = (1.0 + 0j, 0j), (0j, 1.0 + 0j)
def m(P0, P1, k0, k1):
    P0, P1 = np.array([P0]), np.array([P1])
    return float(pk.q_density(P0, P1, k0, k1, a=e0)[0] + pk.q_density(P0, P1, k0, k1, a=e1)[0])
for (khat, pang) in ((np.array([0.8, 0.6]), 2.3), (np.array([1.0, 0.0]), 0.4)):
    for K in (1e-1, 1e-2, 1e-3):
        row = []
        for r in (1e-1, 1e-2, 1e-3):
            k = K * khat; p = r * K * np.array([np.cos(pang), np.sin(pang)]); h = 1e-3 * r * K
            d0 = (m(p[0], p[1], k[0] + h, k[1]) - m(p[0], p[1], k[0] - h, k[1])) / (2 * h)
            d1 = (m(p[0], p[1], k[0], k[1] + h) - m(p[0], p[1], k[0], k[1] - h)) / (2 * h)
            row.append(f"r={r:.0e}: |p||dm|={np.hypot(d0, d1) * r * K:.4f}")
        print(f"khat={khat} |k|={K:.0e}  " + " | ".join(row))
