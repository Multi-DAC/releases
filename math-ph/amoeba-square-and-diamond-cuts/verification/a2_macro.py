r"""A2 statement check (Clawd, 2026-12-07): || W (Q_L(E_L) - Q_glued(E_L)) W^-1 - W V_L D_inf V_L^* W^-1 ||_op -> 0 ?

D_inf is the L-independent 3x3 matrix of kernels on [0,1]^2, built at the LIMIT energy E0 and the fixed eta:
  D_kl(s,t) = sum over (perm, zero j = (w1,w2,w3) = (z_{p1}, z_{p2}, z_{p3})) with p1 = k and column channel l
              (id,(23): l = p1; (12),(123): l = p2; (13),(132): l = p3) of
              sgn_perm eps_j (z_k - E0) e^{i q_j . o_perm} / (2 pi i alpha3_j) * S'_j(nu_perm(s,t)),
  nu_perm(s,t) = A_perm (s,t), S'_j as in a2_kron.py with chi_j(m) = eta_{p2}^{-m1} eta_{p3}^{-m2}.
V_L kernel: (V_L D V_L^*)[x,x'] ~ (1/L) sum_kl u_k^x D_kl(s_x, t_x') z_l^x' (cell centres), u_k = z_k(E_L)^-1.
Run: python -I a2_macro.py
"""
import itertools
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_d3_item1_and_global import build_Q_L_exact, get_deltoid_roots
from verify_d3_partA1_and_stepC import solve_E_for_phase
from a2_probe import q_glued, weights
from a2_kron import PERMS, lattice_S


def macro(L, E0, E_L, eta_of_root, gamma=None):
    """V_L D_inf V_L^* at size L; with gamma, D_inf is the weighted kernel (s/t)^g ((1-t)/(1-s))^g D_kl (Wren's
    interface, 05 Theorem 9C). eta_of_root: dict root-index (E0 ordering) -> eta."""
    zs0, _ = get_deltoid_roots(E0)
    zsL, _ = get_deltoid_roots(E_L)
    match = [int(np.argmin(np.abs(zsL - z))) for z in zs0]   # E0 root i <-> E_L root match[i]
    s = (np.arange(L) + 0.5) / L
    S_, T_ = np.meshgrid(s, s, indexing="ij")
    M = np.zeros((L, L), dtype=complex)
    xs = np.arange(L)[:, None]
    xps = np.arange(L)[None, :]
    for p in itertools.permutations(range(3)):
        w1, w2, w3 = zs0[p[0]], zs0[p[1]], zs0[p[2]]
        al2, al3 = w2 - w1, w3 - w1
        eps = np.sign((np.conj(al2) * al3).imag)
        tau = al2 / al3
        q2, q3 = np.angle(w2), np.angle(w3)
        e2, e3 = 1.0 / eta_of_root[p[1]], 1.0 / eta_of_root[p[2]]
        chi = lambda m, e2=e2, e3=e3: (e2 ** m[0]) * (e3 ** m[1])
        uk = 1.0 / zsL[match[p[0]]]
        for name, sg, A, o, glued in PERMS:
            col = {"id": 0, "(23)": 0, "(12)": 1, "(123)": 1, "(13)": 2, "(132)": 2}[name]
            zl = zsL[match[p[col]]]
            na = A[0][0] * S_ + A[0][1] * T_
            nb = A[1][0] * S_ + A[1][1] * T_
            z = na - tau * nb

            def s_reg(zz, glued=glued, tau=tau, chi=chi):
                Sv, _, _ = lattice_S(zz, tau, chi)
                for m in glued:
                    Sv = Sv - chi(m) / (zz - (m[0] - tau * m[1]))
                return Sv

            on_pole = np.zeros(z.shape, dtype=bool)
            for m in glued:
                on_pole |= np.abs(z - (m[0] - tau * m[1])) < 1e-12
            Sv = s_reg(np.where(on_pole, z + 0.37, z))
            if on_pole.any():   # regular part at a glued pole (id on the diagonal): mean over a small circle
                Sv[on_pole] = np.mean([s_reg(z[on_pole] + 1e-4 * u) for u in (1, -1, 1j, -1j)], axis=0)
            coef = sg * eps * (w1 - E0) * np.exp(1j * (q2 * o[0] + q3 * o[1])) / (2j * np.pi * al3)
            M += (uk ** xs) * (coef * Sv / L) * (zl ** xps)
    if gamma is not None:
        wc = (s / (1 - s)) ** gamma
        M = (wc[:, None] * M) / wc[None, :]
    return M


def main():
    gamma = 0.20
    for which, phis in (("sym", np.array([0.0, 2 * np.pi / 3, -2 * np.pi / 3])), ("star", np.deg2rad([40.0, 40.0, -80.0]))):
        for E0 in ((0.0 + 0.0j, 0.5 + 0.3j, 1.7 + 0.2j) if which == "sym" else (0.5 + 0.3j,)):
            print(f"\n=== eta={which} E0={E0} ===")
            for L in (60, 120, 240, 480):
                E_L, zsL_solver, _ = solve_E_for_phase(E0, L, phis)
                zs0, _ = get_deltoid_roots(E0)
                zsL, _ = get_deltoid_roots(E_L)
                # eta of each E0 root = (matched E_L root)^N'
                eta = {i: zsL[int(np.argmin(np.abs(zsL - zs0[i])))] ** (L + 2) for i in range(3)}
                D = build_Q_L_exact(L, E_L) - q_glued(E_L, L)
                Mc = macro(L, E0, E_L, eta)
                Mw = macro(L, E0, E_L, eta, gamma=gamma)
                w = weights(L, gamma)
                Wd = lambda X: (w[:, None] * X) / w[None, :]
                Dm, Em = Wd(D), Wd(D - Mc)
                Ei = Dm - Mw
                print(f" L={L}: |E_L-E0| {abs(E_L - E0):.1e}; ||Dm||_op {np.linalg.norm(Dm, 2):.4f}; "
                      f"||W(D - V D V*)W^-1||_op {np.linalg.norm(Em, 2):.2e}; interface form "
                      f"||W D W^-1 - V D_inf^(g) V*||_op {np.linalg.norm(Ei, 2):.2e}, _F {np.linalg.norm(Ei):.2e}; "
                      f"eta(deg) {np.round(np.rad2deg(np.angle(list(eta.values()))), 2)}", flush=True)


if __name__ == "__main__":
    main()
