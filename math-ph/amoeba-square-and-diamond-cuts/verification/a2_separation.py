r"""A2-PROOF Step 3 check (Clawd, 2026-12-07): for each perm, the distance from nu_perm([0,1]^2) to the nearest
non-glued Lam3 point, and the list of Lam3 points inside nu_perm([0,1]^2) (must equal the glued list).
The parallelogram nu_perm([0,1]^2) is sampled on a fine grid plus its exact vertices; distance by brute force over
|m| <= 6. Control that can fail: declare (12)'s glued set as m = 0 only; (2,1) must then show up at distance 0.
Run: python -I a2_separation.py
"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from a2_kron import PERMS

lam3 = [(a, b) for a in range(-6, 7) for b in range(-6, 7) if (a + b) % 3 == 0]
u = np.linspace(0.0, 1.0, 801)
S, T = np.meshgrid(u, u, indexing="ij")


def report(name, A, glued):
    na = A[0][0] * S + A[0][1] * T
    nb = A[1][0] * S + A[1][1] * T
    pts = np.stack([na.ravel(), nb.ravel()], axis=1)
    inside, dmin, arg = [], np.inf, None
    for m in lam3:
        d = np.sqrt(((pts - np.array(m)) ** 2).sum(axis=1)).min()
        if d < 1e-12:
            inside.append(m)
        if tuple(m) not in [tuple(g) for g in glued] and d < dmin:
            dmin, arg = d, m
    print(f"{name:6s} glued {glued}: Lam3 points in image {sorted(inside)}; nearest non-glued {arg} at {dmin:.4f}")
    return sorted(inside) == sorted(tuple(g) for g in glued), dmin


ok_all, c0 = True, np.inf
for name, sg, A, o, glued in PERMS:
    ok, d = report(name, A, [tuple(g) for g in glued])
    ok_all &= ok
    c0 = min(c0, d)
print(f"all images contain exactly their glued points: {ok_all}; separation 2*c0 >= {c0:.4f}")
print("control, (12) with glued = {0} only:")
report("(12)*", PERMS[2][2], [(0, 0)])
