r"""A2 claim C1, entrywise (Clawd, 2026-12-07): Q_glued(E) = 2I - S_E^inf G_glued, G_glued = the 10 images, with
G_inf from Wren's exact 1D quadrature (Lemma 7.0, eval_G_inf_1d_quad), at E = E_L(eta_sym).
Controls that can fail: the finite shift (drop row -1); the right-wall images at m = (1,2)/(2,1) swapped.
Run: python -I a2_c1_exact.py
"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_d3_item1_and_global import eval_G_inf_1d_quad
from verify_d3_partA1_and_stepC import solve_E_for_phase
from a2_kron import PERMS
from a2_probe import q_glued
from a2_ginf import g_exact


def g_glued(E, L, swap=False):
    quad = eval_G_inf_1d_quad(E, n_gl=200, max_panel=0.05)
    Np = L + 2
    G = np.zeros((L + 1, L), dtype=complex)      # rows x = -1 .. L-1
    for i, x in enumerate(range(-1, L)):
        for xp in range(L):
            tot = 0j
            for name, sg, A, o, glued in PERMS:
                a0 = A[0][0] * x + A[0][1] * xp + o[0]
                b0 = A[1][0] * x + A[1][1] * xp + o[1]
                for m in glued:
                    if swap and m != (0, 0):
                        m = (m[1], m[0])
                    tot += sg * g_exact(quad, a0 - Np * m[0], b0 - Np * m[1])
            G[i, xp] = tot
    return G


def main():
    phis = np.array([0.0, 2 * np.pi / 3, -2 * np.pi / 3])
    for E0 in (0.0 + 0.0j, 0.5 + 0.3j):
        for L in (20, 33):
            E, _, _ = solve_E_for_phase(E0, L, phis)
            QG = q_glued(E, L, n_gl=600)
            G = g_glued(E, L)
            Q_inf_shift = 2 * np.eye(L) - (G[:-1] - E * G[1:])
            Q_fin_shift = Q_inf_shift.copy()
            Q_fin_shift[0] = 2 * np.eye(L)[0] + E * G[1]
            Gs = g_glued(E, L, swap=True)
            Q_swap = 2 * np.eye(L) - (Gs[:-1] - E * Gs[1:])
            print(f"E0={E0} L={L}: max|Q_glued - (2I - S_E^inf G_glued)| = {np.abs(QG - Q_inf_shift).max():.1e}; "
                  f"controls: finite shift {np.abs(QG - Q_fin_shift).max():.1e}, right images swapped "
                  f"{np.abs(QG - Q_swap).max():.1e}", flush=True)


if __name__ == "__main__":
    main()
