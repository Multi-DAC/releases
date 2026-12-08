r"""A2-PROOF Step 6 (B) check (Clawd, 2026-12-07). Pure kernel, no Q_L:
  M = W_g V_L D_inf V_L^* W_g^-1 - V_L D_inf^(g) V_L^*   (discrete weight vs cell-centre continuum weight).
Claims under test: ||M||_F ~ L^(g-1/2); column 0 l2 norm -> (2^g - 1) L^(g-1/2) sqrt(I0),
  I0 = sum_k int_0^1 |sum_l D_kl(s, 0)|^2 omega(s)^2 ds, omega(s) = (s/(1-s))^g.
Can fail: wrong exponent (slope), wrong constant (ratio column0 / prediction away from 1).
Run: python -I a2_formB_check.py
"""
import os
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_d3_item1_and_global import get_deltoid_roots
from verify_d3_partA1_and_stepC import solve_E_for_phase
from a2_probe import weights
from a2_macro import macro
from dinf import d_inf

g = 0.20
phis = np.array([0.0, 2 * np.pi / 3, -2 * np.pi / 3])
eta_sym = np.exp(1j * phis)
for E0 in (0.0 + 0.0j, 0.5 + 0.3j):
    # I0 by graded Gauss-Legendre on s in (0,1), t = 0
    x, wq = leggauss(200)
    th = np.pi * (x + 1) / 2
    s = (1 - np.cos(th)) / 2
    ws = wq * (np.pi / 4) * np.sin(th)
    zs0, _ = get_deltoid_roots(E0)
    D = d_inf(E0, eta_sym, s, np.zeros_like(s))          # (3,3,n), roots in get_deltoid_roots order
    om2 = (s / (1 - s)) ** (2 * g)
    I0 = float(np.sum(np.sum(np.abs(D.sum(axis=1)) ** 2, axis=0) * om2 * ws))
    print(f"\n=== E0={E0}, eta_sym, g={g}: I0 = {I0:.5f}", flush=True)
    prev = None
    for L in (120, 240, 480, 960):
        E_L, _, _ = solve_E_for_phase(E0, L, phis)
        zsL, _ = get_deltoid_roots(E_L)
        eta = {i: zsL[int(np.argmin(np.abs(zsL - zs0[i])))] ** (L + 2) for i in range(3)}
        Mc = macro(L, E0, E_L, eta)
        Mw = macro(L, E0, E_L, eta, gamma=g)
        w = weights(L, g)
        M = (w[:, None] * Mc) / w[None, :] - Mw
        fro = np.linalg.norm(M)
        c0 = np.linalg.norm(M[:, 0])
        pred = (2 ** g - 1) * L ** (g - 0.5) * np.sqrt(I0)
        slope = "" if prev is None else f" slope {np.log(fro / prev) / np.log(2):+.3f}"
        print(f" L={L}: ||M||_F {fro:.4e}{slope}; ||M||_op {np.linalg.norm(M, 2):.4e}; col0 {c0:.4e}; "
              f"pred col0 {pred:.4e}; ratio {c0 / pred:.3f}; row L-1 {np.linalg.norm(M[-1]):.4e}", flush=True)
        prev = fro
print("DONE exit 0")
