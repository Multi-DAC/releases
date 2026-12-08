r"""A2 proof Step 1 check (Clawd, 2026-12-07): the full 6-image torus sum G_tot vanishes on row x = -1, so the finite
shift in build_Q_L_exact equals the infinite shift applied to G_tot on rows -1..L-1. Same formula as build_Q_L_exact,
evaluated at x = -1. Control that can fail: row x = 0 (must be O(1)), and x = -1 with one image's sign flipped.
Run: python -I a2_row_minus1.py
"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_d3_partA1_and_stepC import solve_E_for_phase


def g_tot_row(L, E, x, flip=None):
    Np = L + 2
    xps = np.arange(L)
    perms = [(+1, (0 * xps, xps + 1, xps + 2)), (-1, (0 * xps, xps + 2, xps + 1)), (-1, (xps + 1, 0 * xps, xps + 2)),
             (-1, (xps + 2, xps + 1, 0 * xps)), (+1, (xps + 2, 0 * xps, xps + 1)), (+1, (xps + 1, xps + 2, 0 * xps))]
    row = np.zeros(L, dtype=complex)
    for theta in (0, 1, 2):
        k2 = np.arange(Np)[:, None]
        k3 = np.arange(Np)[None, :]
        k1 = (-k2 - k3 - theta) % Np
        q1, q2, q3 = (2.0 * np.pi * (k + theta / 3.0) / Np for k in (k1, k2, k3))
        ft = np.fft.ifft2(1.0 / (np.exp(1j * q1) + np.exp(1j * q2) + np.exp(1j * q3) - E))
        for i, (sgn, (z1, z2, z3)) in enumerate(perms):
            s = -sgn if flip == i else sgn
            a = (x + 1 - z2) + z1
            b = (x + 2 - z3) + z1
            row += (s / 3.0) * ft[a % Np, b % Np] * np.exp(2j * np.pi * theta * (a + b) / (3.0 * Np))
    return row


for E0 in (0.0 + 0.0j, 0.5 + 0.3j, 1.7 + 0.2j):
    for L in (20, 61):
        E, _, _ = solve_E_for_phase(E0, L, np.array([0.0, 2 * np.pi / 3, -2 * np.pi / 3]))
        r_m1 = np.abs(g_tot_row(L, E, -1)).max()
        r_0 = np.abs(g_tot_row(L, E, 0)).max()
        r_fl = np.abs(g_tot_row(L, E, -1, flip=3)).max()
        print(f"E0={E0} L={L}: max|G_tot(-1,.)| {r_m1:.1e}; controls: max|G_tot(0,.)| {r_0:.2e}, "
              f"row -1 with image 4 flipped {r_fl:.2e}")
