r"""A2 step 2 (Clawd, 2026-12-07): predict Q_L(E_L) - Q_glued(E_L) from the far field of the images NOT in Q_glued.

Poisson summation of the twisted torus sums in build_Q_L_exact:
    G_tot[x,x'] = sum_perm sgn_perm sum_{m in Lam3} G_inf(n_perm(x,x') - N' m),  Lam3 = {m1 + m2 = 0 mod 3}, N' = L + 2,
    Q_L = 2 I - S_E G_tot.
Hypothesis H: Q_glued = 2 I - S_E G_glued, where G_glued holds the 10 images
    id, (23) at m = 0;  (12), (123), (13), (132) at m = 0 (left corner);  (12), (123) at m = (2,1); (13), (132) at m = (1,2).
Far field (checked in a2_ginf.py): G_inf(n) ~ sum_j eps_j e^{i q_j . n} / (2 pi i l_j(n)),  l_j(n) = alpha2 n_b - alpha3 n_a,
eps_j = sign det A_j. At E_L, e^{-i q_j . N' m} = chi_j(m) is a character of Lam3, so the remaining image sum is
    sum'_m chi_j(m) / l_j(n - N' m) = -(1/(alpha3 N')) S'_j(z),  z = (n_a - tau n_b)/N',  tau = alpha2/alpha3,
    S_j(z) = sum_{m in Lam3} chi_j(m) / (z - (m1 - tau m2))   (twisted Eisenstein-Kronecker series; S' drops the glued m).
S_j is summed exactly along a lattice direction v1 with chi(v1) != 1 (closed form), then over the other direction
(exponentially convergent). Prediction Pred = -S_E P, P = sum_perm sgn sum_j eps_j e^{i q_j . n} (-1/(2 pi i alpha3 N')) S'_j(z).
Controls that can fail: (i) the closed-form row sum against brute-force symmetric partial sums; (ii) Pred with the right
corner's glued terms NOT removed (should fail at the BR corner); (iii) Pred with the conjugate character.
Run: python -I a2_kron.py
"""
import itertools
import os
import sys
import time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_d3_item1_and_global import build_Q_L_exact, get_deltoid_roots
from verify_d3_partA1_and_stepC import solve_E_for_phase
from a2_probe import q_glued, weights

# (name, sign, A, o, glued m's): (a, b) = A @ (x, x') + o, matching build_Q_L_exact's perms
PERMS = [
    ("id", +1, ((1, -1), (1, -1)), (0, 0), [(0, 0)]),
    ("(23)", -1, ((1, -1), (1, -1)), (-1, 1), [(0, 0)]),
    ("(12)", -1, ((1, 1), (1, 0)), (2, 1), [(0, 0), (2, 1)]),
    ("(123)", +1, ((1, 1), (1, 0)), (3, 3), [(0, 0), (2, 1)]),
    ("(13)", -1, ((1, 0), (1, 1)), (2, 4), [(0, 0), (1, 2)]),
    ("(132)", +1, ((1, 0), (1, 1)), (0, 3), [(0, 0), (1, 2)]),
]


def row_sum(W, a):
    """sum_j e^{2 pi i j a} / (W - j), 0 < a < 1, symmetric partial sums (closed form, overflow-safe)."""
    out = np.empty_like(W)
    up = W.imag >= 0
    Wu, Wd = W[up], W[~up]
    out[up] = -2j * np.pi * np.exp(2j * np.pi * a * Wu) / (1.0 - np.exp(2j * np.pi * Wu))
    out[~up] = 2j * np.pi * np.exp(2j * np.pi * (a - 1.0) * Wd) / (1.0 - np.exp(-2j * np.pi * Wd))
    return out


def lattice_S(z, tau, chi, tol=40.0):
    """S(z) = sum_{m in Lam3} chi(m) / (z - (m1 - tau m2)); chi(m) callable on integer pairs."""
    gam = lambda m: m[0] - tau * m[1]
    cands = [((1, -1), (0, 3)), ((0, 3), (1, -1))]
    for v1, v2 in cands:
        c1 = chi(v1)
        if abs(c1 - 1.0) > 1e-9:
            break
    else:
        raise ValueError("chi trivial on Lam3: pole locus")
    a = (np.angle(c1) / (2 * np.pi)) % 1.0
    g1, g2, c2 = gam(v1), gam(v2), chi(v2)
    slope = abs((g2 / g1).imag)
    rate = 2 * np.pi * min(a, 1 - a)
    K = int(np.ceil((tol / rate + np.abs((z / g1).imag).max()) / slope)) + 2
    S = np.zeros_like(z)
    for k in range(-K, K + 1):
        S += (c2 ** k) * row_sum((z - k * g2) / g1, a) / g1
    return S, K, (v1, v2, a)


def predict(L, E_L, drop_right=True, chi_mode="true", finite_shift=False):
    Np = L + 2
    zs, _ = get_deltoid_roots(E_L)
    x = np.arange(-1, L)[:, None].astype(float)     # row -1 too: Q_glued's infinite operators use the infinite shift
    xp = np.arange(L)[None, :].astype(float)
    P = np.zeros((L + 1, L), dtype=complex)
    Kmax = 0
    for p in itertools.permutations(range(3)):
        w1, w2, w3 = zs[p[0]], zs[p[1]], zs[p[2]]
        al2, al3 = w2 - w1, w3 - w1
        eps = np.sign((np.conj(al2) * al3).imag)
        tau = al2 / al3
        q2, q3 = np.angle(w2), np.angle(w3)
        e2, e3 = w2 ** (-Np), w3 ** (-Np)          # chi(m) = e2^m1 e3^m2, exact at E_L

        def chi(m, e2=e2, e3=e3):
            if chi_mode == "true":
                return (e2 ** m[0]) * (e3 ** m[1])
            return np.conj((e2 ** m[0]) * (e3 ** m[1]))   # control (iii): the conjugate character (never trivial)

        for name, sg, A, o, glued in PERMS:
            a = A[0][0] * x + A[0][1] * xp + o[0]
            b = A[1][0] * x + A[1][1] * xp + o[1]
            z = (a - tau * b) / Np
            used = [m for m in glued if drop_right or m == (0, 0)]

            def s_reg(zz, used=used, tau=tau, chi=chi):
                S, K, _ = lattice_S(zz, tau, chi)
                for m in used:
                    S = S - chi(m) / (zz - (m[0] - tau * m[1]))
                return S, K

            on_pole = np.zeros(z.shape, dtype=bool)
            for m in used:
                on_pole |= np.abs(z - (m[0] - tau * m[1])) < 1e-12
            z_safe = np.where(on_pole, z + 0.37, z)
            S, K = s_reg(z_safe)
            if on_pole.any():   # regular part at an exact glued pole: mean over a small circle (error O(h^2))
                zp, h = z[on_pole], 1e-4
                S[on_pole] = np.mean([s_reg(zp + h * u)[0] for u in (1, -1, 1j, -1j)], axis=0)
            Kmax = max(Kmax, K)
            ph = np.exp(1j * (q2 * a + q3 * b))
            P += sg * eps * ph * (-1.0 / (2j * np.pi * al3 * Np)) * S
    SP = P[:-1] - E_L * P[1:]                        # (S_E P)[x] = P[x-1] - E P[x], x = 0..L-1, with P[-1] kept
    if finite_shift:                                 # control: the finite shift drops P[-1] (wrong for Q_glued)
        SP[0] = -E_L * P[1]
    return -SP, Kmax


def control_rowsum():
    rng = np.random.default_rng(1)
    W = rng.normal(size=6) * 0.7 + 1j * rng.normal(size=6) * 0.5
    worst = 0.0
    for a in (0.13, 0.5, 0.87):
        J = 200000
        j = np.arange(-J, J + 1)
        brute = np.array([np.sum(np.exp(2j * np.pi * j * a) / (w - j)) for w in W])
        worst = max(worst, np.max(np.abs(brute - row_sum(W, a))))
    return worst


def main():
    print(f"control (i): closed-form row sum vs brute symmetric partial sums (J=2e5): max diff {control_rowsum():.1e}")
    gamma = 0.20
    for which, phis in (("sym", np.array([0.0, 2 * np.pi / 3, -2 * np.pi / 3])), ("star", np.deg2rad([40.0, 40.0, -80.0]))):
        for E0 in (0.0 + 0.0j, 0.5 + 0.3j):
            print(f"\n=== eta={which} E0={E0} ===")
            for L in (60, 120, 240, 480):
                t0 = time.time()
                E_L, _, _ = solve_E_for_phase(E0, L, phis)
                D = build_Q_L_exact(L, E_L) - q_glued(E_L, L)
                Pr, K = predict(L, E_L)
                w = weights(L, gamma)
                Wd = lambda M: (w[:, None] * M) / w[None, :]
                Dm, Em = Wd(D), Wd(D - Pr)
                line = (f" L={L}: ||D||_F {np.linalg.norm(D):.4f} ||D-Pred||_F {np.linalg.norm(D - Pr):.2e} | weighted: "
                        f"||Dm||_op {np.linalg.norm(Dm, 2):.4f} ||Dm-Predm||_op {np.linalg.norm(Em, 2):.2e} "
                        f"||Dm-Predm||_F {np.linalg.norm(Em):.2e} | max entry err*L {L * np.abs(D - Pr).max():.3f} "
                        f"(K={K}, {time.time() - t0:.0f}s)")
                if L in (120, 480):
                    Pr2, _ = predict(L, E_L, drop_right=False)
                    Pr3, _ = predict(L, E_L, chi_mode="ctrl")
                    k = max(4, L // 20)
                    line += (f"\n    control (ii) right glued kept: ||D-Pred||_F {np.linalg.norm(D - Pr2):.2e} "
                             f"(BR block {np.linalg.norm((D - Pr2)[-k:, -k:]):.2e}); control (iii) wrong chi: "
                             f"||D-Pred||_F {np.linalg.norm(D - Pr3):.2e}")
                print(line, flush=True)


if __name__ == "__main__":
    main()
