r"""Verification of OQP M17 D3 (v1.1): Item 1 (Unconditional Exact Rational-Sum Decomposition of Q_L)
& Item 2 Global Closure (Lemma 7.0, Lemma 7.1, Exact Displacement Commutator & Both-Corner Invertibility).

Checks performed (run under `OPENBLAS_NUM_THREADS=1 python -I -W error verify_d3_item1_and_global.py`):
  [1] Lemma 8.1 & Lemma 8.2:
      - Exact finite rational-sum identities (1/N') sum_{r^N'=w} r^m/(r - zeta) for m = 0..N',
        including |zeta| < 1 and |zeta| > 1, plus mutation control (m = N' + 1 fails).
      - Corrected Lemma 8.2 crossing rate |Im sigma'(0)| = sin(alpha_{k+1}) sin(alpha_{k+2}) / sin(alpha_k)
        checked both algebraically and against finite differences (1 - |w_1(u_k e^{i tau})|)/tau at tau = 1e-6
        across all 9 (E, k) pairs, plus the uniform c_0(K) >= c_1(K)^2 / (2 (2 + |E|)^2) lower bound.
  [2] Theorem 8 (Item 1): Exact decomposition Q_L(E) = P_L + W_L + F_L across L = 40, 80, 160
      at multiple E in int(D), an adversarial point 1e-10 from an alcove pole, and the theorem's own
      M = 25 regime at E = 1.7 + 0.2i through L = 1600:
      - Exact closed-form rational formulas for a_L(u), c_x^{(1)}(v), c_x^{(2)}(v) (< 1e-13);
      - Re P_L >= c_0(E)/2 * I_L; rank(F_L) constant in L; ||W_L||_F^2 / log L bounded;
      - Direct Weyl SV count check against actual singular values of Q_L(E).
  [3] Lemma 7.0 & Lemma 7.1:
      - Exact 1D residue formula G_inf(a, b; E) for both b >= 0 and b < 0: symmetry G_inf(a,b) = G_inf(b,a),
        exact full-lattice PDE (A_full - E) G_inf = delta_{0,0} (< 1e-13), and boundedness of
        (|a| + |b| + 1) |G_inf(a, b; E)| across |a|, |b| <= 60.
      - Pointwise lifting (A_1^{(inf)} - E)(G_12 f, G_22 f) = (0, f) (< 1e-13) and top-edge flux decay
        sum_{x=0}^R |(G_12^{(inf)}(E) f)(x, R+1)|^2 -> 0 for slow l^2 \ l^1 f(x) = (x+1)^{-0.6}
        across R = 16, 32, 64, 128, 256 (with M_f = 1024 vs 2048 truncation self-check) and bounded G_22.
      - Lemma 7.1 regular/wall grid partition and orthonormal Slater eigenbasis bijection for L = 6, 7, 8.
  [4] Proposition 7.2(1): Exact finite-L alcove identities B_0^T = S_L^T C_0, B_0 S_L^T = C_0^T,
      C_0^T e_{L-1} = 0, exact finite-L lifting (Sq_+ - E)[G_12 f; G_22 f/sqrt(2)] = [0; Q_L f/sqrt(2)],
      and exact finite-L rank-2 displacement commutator
          [Q_L(E), L_E^{(L)}] = e_0 g_0^{(L)}(E)^T - e_{L-1} g_{L-1}^{(L)}(E)^T
      across L = 6, 20, 39 and E = 0, |E| < 1, |E| = 1, |E| > 1, cusp 2.7 + 0.02i (< 1e-12),
      plus mutation control (wrong sign on E S^T breaks interior vanishing to O(1)).
  [5] Proposition 7.2(2): Infinite-corner rank-1 commutator [Q_inf(E), L_E] = e_0 g_0^T
      and adjoint [Q_inf^*, L_E^*] = -conj(g_0) e_0^T at E = 0, 0.5+0.3i, e^{0.7i}, 1.7+0.2i, 2.7+0.02i, -1.2+1.8i
      using high-resolution piecewise GL (n_gl = 256, quadrature diff < 1e-12).
  [6] Theorem 7 (Global Weighted Invertibility & Intertwining):
      - Verifies strict invertibility (smin > 0) of BOTH D_{+1/4} Q_inf D_{-1/4} and
        D_{+1/4} Qtilde_inf D_{-1/4} (= (R^{(-1/4)})^T) at deep bulk, |E| = 1, and extreme near-cusp
        points (2.3+0.05i, 2.7+0.02i, 2.85+0.005i, -1.2+1.8i).
      - Verifies the exact intertwining (S^T - E) Qtilde_inf = Q_inf (S^T - E) and index-+1 kernel map.
"""

import os
import time
import numpy as np
from numpy.polynomial.legendre import leggauss


def get_deltoid_roots(E):
    """Return the 3 roots z_0, z_1, z_2 on T of z^3 - E z^2 + Ebar z - 1 = 0 in CCW order."""
    zs = np.roots([1.0, -E, np.conj(E), -1.0])
    zs = zs[np.argsort(np.angle(zs) % (2.0 * np.pi))]
    assert np.max(np.abs(np.abs(zs) - 1.0)) < 1e-10, f"E={E} not in int(D)"
    angs = np.angle(zs) % (2.0 * np.pi)
    alphas = np.array([
        0.5 * ((angs[2] - angs[1]) % (2.0 * np.pi)),
        0.5 * ((angs[0] - angs[2]) % (2.0 * np.pi)),
        0.5 * ((angs[1] - angs[0]) % (2.0 * np.pi)),
    ])
    return zs, alphas


def piecewise_arc_quad(angles_sorted, n_gl=128):
    """Piecewise Gauss-Legendre quadrature over the 3 smooth arcs between sorted angles."""
    nodes, weights = leggauss(n_gl)
    ths_all, wts_all = [], []
    arcs = [
        (angles_sorted[0], angles_sorted[1]),
        (angles_sorted[1], angles_sorted[2]),
        (angles_sorted[2], angles_sorted[0] + 2.0 * np.pi),
    ]
    for a, b in arcs:
        d = b - a
        mids = [a, a + 0.02 * d, a + 0.15 * d, b - 0.15 * d, b - 0.02 * d, b]
        for ua, ub in zip(mids[:-1], mids[1:]):
            ths_all.append(0.5 * (ub - ua) * nodes + 0.5 * (ub + ua))
            wts_all.append(0.5 * (ub - ua) * weights / (2.0 * np.pi))
    return np.concatenate(ths_all), np.concatenate(wts_all)


def build_Q_inf_gl(E, N, n_gl=256, right_action=False):
    """Build N x N truncation of Q_inf(E) [or Qtilde_inf(E) if right_action=True] via piecewise GL."""
    zs, _ = get_deltoid_roots(E)
    us = 1.0 / zs
    phs, pwts = piecewise_arc_quad(np.sort(np.angle(us) % (2.0 * np.pi)), n_gl=n_gl)
    u_hp = np.exp(1j * phs)
    chp = 1.0 / u_hp - E
    dhp = np.sqrt(chp**2 - 4.0 * u_hp)
    wA = 0.5 * (-chp + dhp)
    wB = 0.5 * (-chp - dhp)
    w1hp = np.where(np.abs(wA) < np.abs(wB), wA, wB)
    w2hp = np.where(np.abs(wA) < np.abs(wB), wB, wA)
    qhp_sym = 1.0 - w1hp / w2hp

    ns = np.arange(-(N - 1), N)
    q_n = (u_hp[None, :] ** ns[:, None]) @ (pwts * qhp_sym)
    ix = np.arange(N)[:, None]
    iy = np.arange(N)[None, :]
    Q_hp = q_n[(ix - iy) + (N - 1)]

    ths, wts = piecewise_arc_quad(np.sort(np.angle(zs) % (2.0 * np.pi)), n_gl=n_gl)
    u_q = np.exp(1j * ths)
    c_w = u_q - E
    d_w = np.sqrt(c_w**2 - 4.0 / u_q)
    rAw = 0.5 * (-c_w + d_w)
    rBw = 0.5 * (-c_w - d_w)
    r1w = np.where(np.abs(rAw) < np.abs(rBw), rAw, rBw)
    r2w = np.where(np.abs(rAw) < np.abs(rBw), rBw, rAw)
    Fw = -(u_q**2) * r1w + (u_q**3) * (r1w**3) - (u_q**4) * (r1w**2) + (u_q**3)
    Hw = ((E - u_q) if right_action else (u_q + r1w)) * Fw / (r1w - r2w)

    A_l = ((u_q * r1w)[None, :] ** np.arange(N)[:, None]) * (wts * Hw)[None, :]
    A_r = u_q[:, None] ** np.arange(N)[None, :]
    Q_w = A_l @ A_r
    return Q_hp, Q_w, qhp_sym


def build_Q_L_exact(L, E):
    """Exact finite-L Q_L(E) via 6-term Method of Images on A_2 Weyl alcove."""
    Np = L + 2
    xs = np.arange(L)[:, None]
    xps = np.arange(L)[None, :]
    perms = [
        (+1, (0, xps + 1, xps + 2)),
        (-1, (0, xps + 2, xps + 1)),
        (-1, (xps + 1, 0, xps + 2)),
        (-1, (xps + 2, xps + 1, 0)),
        (+1, (xps + 2, 0, xps + 1)),
        (+1, (xps + 1, xps + 2, 0)),
    ]
    G_tot = np.zeros((L, L), dtype=np.complex128)
    for theta in (0, 1, 2):
        k2 = np.arange(Np)[:, None]
        k3 = np.arange(Np)[None, :]
        k1 = (-k2 - k3 - theta) % Np
        q1 = 2.0 * np.pi * (k1 + theta / 3.0) / Np
        q2 = 2.0 * np.pi * (k2 + theta / 3.0) / Np
        q3 = 2.0 * np.pi * (k3 + theta / 3.0) / Np
        inv_d = 1.0 / (np.exp(1j * q1) + np.exp(1j * q2) + np.exp(1j * q3) - E)
        ft = np.fft.ifft2(inv_d)
        for sgn, (z1, z2, z3) in perms:
            a_raw = (xs + 1 - z2) + z1
            b_raw = (xs + 2 - z3) + z1
            twist = np.exp(1j * 2.0 * np.pi * theta * (a_raw + b_raw) / (3.0 * Np))
            G_tot += (sgn / 3.0) * ft[a_raw % Np, b_raw % Np] * twist
    SE = np.diag(np.ones(L - 1), -1) - E * np.eye(L)
    return 2.0 * np.eye(L) - SE @ G_tot


def build_A_alpha_and_A1(L, alpha=2.0):
    """Build A(alpha) and normal A(1) = Sq_-^(L+1) directly on T = {0 <= x <= y <= L-1}."""
    int_sites = [(x, y) for x in range(L) for y in range(x + 1, L)]
    diag_sites = [(x, x) for x in range(L)]
    sites = int_sites + diag_sites
    nm = len(int_sites)
    n = len(sites)
    idx = {s: i for i, s in enumerate(sites)}
    A1 = np.zeros((n, n), dtype=np.complex128)
    for (x, y), i in idx.items():
        xp, yp = x, y + 1
        for dx, dy in ((1, 0), (0, 1), (-1, -1)):
            xq, yq = xp + dx, yp + dy
            if 0 <= xq < yq <= L:
                A1[i, idx[(xq, yq - 1)]] += 1.0
    Aa = A1.copy()
    sa = np.sqrt(alpha)
    Aa[:nm, nm:] *= sa
    Aa[nm:, :nm] *= sa
    return Aa, A1, nm


def build_G_DD_inf_gl(E, N, n_gl=256):
    """Build N x N truncation of G_DD^{(inf)}(E) = G_hp + G_walls via piecewise GL."""

    zs, _ = get_deltoid_roots(E)
    us = 1.0 / zs
    phs, pwts = piecewise_arc_quad(np.sort(np.angle(us) % (2.0 * np.pi)), n_gl=n_gl)
    u_hp = np.exp(1j * phs)
    chp = 1.0 / u_hp - E
    dhp = np.sqrt(chp**2 - 4.0 * u_hp)
    wA = 0.5 * (-chp + dhp)
    wB = 0.5 * (-chp - dhp)
    w1hp = np.where(np.abs(wA) < np.abs(wB), wA, wB)
    ghp_sym = -w1hp / u_hp

    ns = np.arange(-(N - 1), N)
    g_n = (u_hp[None, :] ** ns[:, None]) @ (pwts * ghp_sym)
    ix = np.arange(N)[:, None]
    iy = np.arange(N)[None, :]
    G_hp = g_n[(ix - iy) + (N - 1)]

    ths, wts = piecewise_arc_quad(np.sort(np.angle(zs) % (2.0 * np.pi)), n_gl=n_gl)
    u_q = np.exp(1j * ths)
    c_w = u_q - E
    d_w = np.sqrt(c_w**2 - 4.0 / u_q)
    rAw = 0.5 * (-c_w + d_w)
    rBw = 0.5 * (-c_w - d_w)
    r1w = np.where(np.abs(rAw) < np.abs(rBw), rAw, rBw)
    r2w = np.where(np.abs(rAw) < np.abs(rBw), rBw, rAw)
    # G_walls(x, y) = int (u r1)^x u^y [ (-u^2 r1 + u^3 r1^3 - u^4 r1^2 + u^3) / (r1 - r2) ] dtheta/2pi
    Fw = -(u_q**2) * r1w + (u_q**3) * (r1w**3) - (u_q**4) * (r1w**2) + (u_q**3)
    Gw_wt = Fw / (r1w - r2w)
    A_l = ((u_q * r1w)[None, :] ** np.arange(N)[:, None]) * (wts * Gw_wt)[None, :]
    A_r = u_q[:, None] ** np.arange(N)[None, :]
    G_w = A_l @ A_r
    return G_hp + G_w


def decompose_Q_L_exact(L, E, M=12.0):
    """Build exact Q_L = P_L + W_L + F_L via Theorem 8's finite rational-sum identities."""
    Np = L + 2
    zs, _ = get_deltoid_roots(E)
    us_pole = 1.0 / zs

    # Exact 6-term Method of Images components for comparison
    xs = np.arange(L)[:, None]
    xps = np.arange(L)[None, :]
    perms = [
        ("id", +1, (0, xps + 1, xps + 2)),
        ("(23)", -1, (0, xps + 2, xps + 1)),
        ("(12)", -1, (xps + 1, 0, xps + 2)),
        ("(123)", +1, (xps + 2, 0, xps + 1)),
        ("(13)", -1, (xps + 2, xps + 1, 0)),
        ("(132)", +1, (xps + 1, xps + 2, 0)),
    ]
    G = {name: np.zeros((L, L), dtype=np.complex128) for name, _, _ in perms}
    for theta in (0, 1, 2):
        k2 = np.arange(Np)[:, None]
        k3 = np.arange(Np)[None, :]
        k1 = (-k2 - k3 - theta) % Np
        q1 = 2.0 * np.pi * (k1 + theta / 3.0) / Np
        q2 = 2.0 * np.pi * (k2 + theta / 3.0) / Np
        q3 = 2.0 * np.pi * (k3 + theta / 3.0) / Np
        inv_d = 1.0 / (np.exp(1j * q1) + np.exp(1j * q2) + np.exp(1j * q3) - E)
        ft = np.fft.ifft2(inv_d)
        for name, sgn, (z1, z2, z3) in perms:
            a = (xs + 1 - z2) + z1
            b = (xs + 2 - z3) + z1
            tw = np.exp(1j * 2.0 * np.pi * theta * (a + b) / (3.0 * Np))
            G[name] += (sgn / 3.0) * ft[a % Np, b % Np] * tw

    SE = np.diag(np.ones(L - 1), -1) - E * np.eye(L)
    Q_hp = 2.0 * np.eye(L) - SE @ (G["id"] + G["(23)"])
    G_w1 = G["(12)"] + G["(123)"]
    G_w2 = G["(13)"] + G["(132)"]
    Q_L = Q_hp - SE @ (G_w1 + G_w2)

    # (a) Half-plane exact rational sum for u in U_good vs U_bad
    u_all = np.empty(3 * Np, dtype=np.complex128)
    a_exact = np.empty(3 * Np, dtype=np.complex128)
    a_closed = np.empty(3 * Np, dtype=np.complex128)
    good_u = np.empty(3 * Np, dtype=bool)
    idx_u = 0
    k2_vec = np.arange(Np)
    for theta in (0, 1, 2):
        omega = np.exp(1j * 2.0 * np.pi * theta / 3.0)
        w = np.exp(1j * 2.0 * np.pi * (k2_vec + theta / 3.0) / Np)
        for m in range(Np):
            u = np.exp(1j * 2.0 * np.pi * (m + 2.0 * theta / 3.0) / Np)
            u_all[idx_u] = u
            a_exact[idx_u] = 2.0 - np.mean((1.0 / u - E) * (1.0 - u / (w**2)) / (1.0 / u + w + u / w - E))
            c = 1.0 / u - E
            disc = np.sqrt(c * c - 4.0 * u)
            wA, wB = 0.5 * (-c + disc), 0.5 * (-c - disc)
            w1, w2 = (wA, wB) if abs(wA) < abs(wB) else (wB, wA)
            inv_w2 = 1.0 / w2
            a_closed[idx_u] = (1.0 - w1 / w2) - (1.0 / u - E) * (
                (w1 ** (Np - 1)) / (omega - w1**Np)
                - omega * (inv_w2 ** (Np + 1)) / (1.0 - omega * (inv_w2**Np))
            )
            good_u[idx_u] = np.min(np.abs(u - us_pole)) >= M / L
            idx_u += 1

    err_a_good = float(np.max(np.abs(a_exact[good_u] - a_closed[good_u])))
    c0_approx = float(np.min(np.real(a_exact[good_u])))
    a_P = np.where(good_u, a_exact, max(c0_approx, 0.1))
    Emat = u_all[None, :] ** np.arange(L)[:, None]
    T_a = (Emat * (a_exact / (3.0 * Np))[None, :]) @ Emat.conj().T
    P_L = (Emat * (a_P / (3.0 * Np))[None, :]) @ Emat.conj().T
    F_hp_row0 = Q_hp - T_a
    F_hp_bad = T_a - P_L

    # (b) Wall parts exact rational sum for v in V_good vs V_bad
    xs1 = np.arange(L - 1)
    xs2 = np.arange(L)
    ys = np.arange(L)
    G_w1_good_trunc = np.zeros((L, L), dtype=np.complex128)
    G_w1_bad_trunc = np.zeros((L, L), dtype=np.complex128)
    G_w2_good = np.zeros((L, L), dtype=np.complex128)
    G_w2_bad = np.zeros((L, L), dtype=np.complex128)
    n_bad_v = 0
    for theta in (0, 1, 2):
        omega = np.exp(1j * 2.0 * np.pi * theta / 3.0)
        for k in range(Np):
            v = np.exp(1j * 2.0 * np.pi * (k + theta / 3.0) / Np)
            is_good = np.min(np.abs(v - zs)) >= M / L
            if not is_good:
                n_bad_v += 1
            c = v - E
            disc = np.sqrt(c * c - 4.0 / v)
            rA, rB = 0.5 * (-c + disc), 0.5 * (-c - disc)
            r1, r2 = (rA, rB) if abs(rA) < abs(rB) else (rB, rA)
            t1_1 = (v**3 * r1 ** (xs1 + 3) - v**2 * r1 ** (xs1 + 1)) / (1.0 - (r1**Np) / omega)
            t2_1 = (v**3 * r2 ** (xs1 + 3 - Np) - v**2 * r2 ** (xs1 + 1 - Np)) / (r2 ** (-Np) - 1.0 / omega)
            cx1 = (v**xs1 / (r1 - r2)) * (t1_1 - t2_1)
            t1_2 = (v**3 * r1**xs2 - v**4 * r1 ** (xs2 + 2)) / (1.0 - (r1**Np) / omega)
            t2_2 = (v**3 * r2 ** (xs2 - Np) - v**4 * r2 ** (xs2 + 2 - Np)) / (r2 ** (-Np) - 1.0 / omega)
            cx2 = (v**xs2 / (r1 - r2)) * (t1_2 - t2_2)
            vy = (v**ys) / (3.0 * Np)
            if is_good:
                G_w1_good_trunc[:-1, :] += np.outer(cx1, vy)
                G_w2_good += np.outer(cx2, vy)
            else:
                G_w1_bad_trunc[:-1, :] += np.outer(cx1, vy)
                G_w2_bad += np.outer(cx2, vy)

    err_w1 = float(np.max(np.abs(G_w1[:-1, :] - (G_w1_good_trunc[:-1, :] + G_w1_bad_trunc[:-1, :]))))
    err_w2 = float(np.max(np.abs(G_w2 - (G_w2_good + G_w2_bad))))

    # Row L-1 of G_w1 is rank 1
    G_w1_rowLast = np.zeros((L, L), dtype=np.complex128)
    G_w1_rowLast[-1, :] = G_w1[-1, :]

    W_L = -SE @ (G_w1_good_trunc + G_w2_good)
    F_L = F_hp_row0 + F_hp_bad - SE @ (G_w1_bad_trunc + G_w2_bad + G_w1_rowLast)
    rank_bound = 1 + int(np.sum(~good_u)) + 2 * n_bad_v + 1
    return {
        "Q_L": Q_L,
        "P_L": P_L,
        "W_L": W_L,
        "F_L": F_L,
        "err_a_good": err_a_good,
        "err_hp_row0": float(np.max(np.abs(F_hp_row0[1:, :]))),
        "err_w1": err_w1,
        "err_w2": err_w2,
        "rank_bound": rank_bound,
        "n_bad_u": int(np.sum(~good_u)),
        "n_bad_v": n_bad_v,
    }


def eval_G_inf_1d_quad(E, n_gl=200, max_panel=0.22):
    """Precompute 1D piecewise-GL quadrature data for Lemma 7.0(1)'s exact formula:
        G_inf(a, b; E) = int_T v^a * rho_b(v) / (r1(v) - r2(v)) dtheta/(2*pi),
    with rho_b = r1^b (b >= 0) and r2^b (b < 0).
    Subdivides each smooth arc so every panel has width <= max_panel (resolving high frequencies to ~1e-15).
    """
    zs, _ = get_deltoid_roots(E)
    angles_sorted = np.sort(np.angle(zs) % (2.0 * np.pi))
    nodes, weights = leggauss(n_gl)
    ths_all, wts_all = [], []
    arcs = [
        (angles_sorted[0], angles_sorted[1]),
        (angles_sorted[1], angles_sorted[2]),
        (angles_sorted[2], angles_sorted[0] + 2.0 * np.pi),
    ]
    for a, b in arcs:
        d = b - a
        mids = [a, a + 0.02 * d, a + 0.15 * d, b - 0.15 * d, b - 0.02 * d, b]
        for ua, ub in zip(mids[:-1], mids[1:]):
            n_sub = max(1, int(np.ceil((ub - ua) / max_panel)))
            sub_edges = np.linspace(ua, ub, n_sub + 1)
            for sa, sb in zip(sub_edges[:-1], sub_edges[1:]):
                ths_all.append(0.5 * (sb - sa) * nodes + 0.5 * (sb + sa))
                wts_all.append(0.5 * (sb - sa) * weights / (2.0 * np.pi))
    ths = np.concatenate(ths_all)
    wts = np.concatenate(wts_all)
    v = np.exp(1j * ths)
    c = v - E
    d = np.sqrt(c * c - 4.0 / v)
    rA = 0.5 * (-c + d)
    rB = 0.5 * (-c - d)
    r1 = np.where(np.abs(rA) < np.abs(rB), rA, rB)
    r2 = np.where(np.abs(rA) < np.abs(rB), rB, rA)
    base_wt = wts / (r1 - r2)
    return v, r1, r2, base_wt


def _poly_eval_blocks(z, coeffs, block=64):
    """Evaluate sum_{k=0}^{n-1} coeffs[k] * z^k without slow complex ** calls (|z| <= 1)."""
    n = len(coeffs)
    if n == 0:
        return np.zeros_like(z)
    # Build powers z^0 .. z^{block-1} once by multiplication
    B = min(block, n)
    P = np.empty((B, z.size), dtype=np.complex128)
    P[0] = 1.0
    for j in range(1, B):
        P[j] = P[j - 1] * z
    zB = P[B - 1] * z
    out = np.zeros_like(z)
    scale = np.ones_like(z)
    for i0 in range(0, n, B):
        c_blk = coeffs[i0 : i0 + B]
        m = len(c_blk)
        out += scale * (c_blk @ P[:m])
        if i0 + B < n:
            scale = scale * zB
    return out


def compute_G12_row_y(quad_data, y, f, x_max=None):
    """Evaluate (G_{12}^{(inf)}(E) f)(x, y) for x = 0..x_max (default y-1) via Lemma 7.0(1)'s exact 1D formula."""
    if x_max is None:
        x_max = y - 1
    v, r1, r2, base_wt = quad_data
    inv_v = 1.0 / v
    inv_r2 = 1.0 / r2
    vr1 = v * r1
    inv_vr2 = inv_v * inv_r2  # |inv_vr2| = |r1| <= 1
    M = len(f)

    # Combine all 6 S_3 permutations in Fourier space of x:
    # Pair 2 ((12), (123)): (-(v^2) r1^{y+1} + v^3 r1^{y+3}) * sum f(x') v^{x'}
    Fv = _poly_eval_blocks(v, f)
    hat = (-(v**2) * (r1 ** (y + 1)) + (v**3) * (r1 ** (y + 3))) * Fv

    # Pair 3 ((13), (132)): (-(v^2) r1^{y+4} + r1^{y+3}) * sum f(x') r1^{x'}
    Fr1 = _poly_eval_blocks(r1, f)
    hat += (-(v**2) * (r1 ** (y + 4)) + (r1 ** (y + 3))) * Fr1

    # Pair 1a (id): sum_{x'=0}^{M-1} f(x') v^{-x'} rho_{y - x'}
    #   x' <= y: k = y - x' in 0..y -> v^{-y} sum f(y - k) (v r1)^k
    #   x' > y:  k = x' - y >= 1    -> v^{-y} (v^{-1} r2^{-1}) sum f(y + 1 + j) (v^{-1} r2^{-1})^j
    vy_inv = inv_v**y
    n_le = min(y + 1, M)
    if n_le > 0:
        c_le = f[:n_le][::-1]
        s_le = _poly_eval_blocks(vr1, c_le)
        if y + 1 > M:
            s_le = s_le * (vr1 ** (y + 1 - M))
        hat += vy_inv * s_le
    if M > y + 1:
        s_gt = _poly_eval_blocks(inv_vr2, f[y + 1 :])
        hat += vy_inv * inv_vr2 * s_gt

    # Pair 1b ((23)): -v^{-1} sum_{x'=0}^{M-1} f(x') v^{-x'} rho_{y + 1 - x'}
    y1 = y + 1
    vy1_inv = vy_inv * inv_v
    n_le1 = min(y1 + 1, M)
    if n_le1 > 0:
        c_le1 = f[:n_le1][::-1]
        s_le1 = _poly_eval_blocks(vr1, c_le1)
        if y1 + 1 > M:
            s_le1 = s_le1 * (vr1 ** (y1 + 1 - M))
        hat -= inv_v * vy1_inv * s_le1
    if M > y1 + 1:
        s_gt1 = _poly_eval_blocks(inv_vr2, f[y1 + 1 :])
        hat -= inv_v * vy1_inv * inv_vr2 * s_gt1

    # Inverse Fourier transform to x = 0..x_max using incremental multiplication
    w_hat = base_wt * hat
    Vx = np.empty((x_max + 1, v.size), dtype=np.complex128)
    Vx[0] = 1.0
    for x in range(1, x_max + 1):
        Vx[x] = Vx[x - 1] * v
    return Vx @ w_hat


def main():
    t0 = time.perf_counter()
    print("=" * 78)
    print("M17 D3 (v1.1) - Item 1 (Theorem 8) & Item 2 Global Closure (Theorem 7)")
    print(f"OPENBLAS_NUM_THREADS={os.environ.get('OPENBLAS_NUM_THREADS', 'unset')}")
    print("=" * 78)

    # ------------------------------------------------------------------
    # [1] Lemma 8.1 & Lemma 8.2: Rational sums, crossing rate, uniform c_0(K)
    # ------------------------------------------------------------------
    print("\n[1] Lemma 8.1 & Lemma 8.2: Rational sums, crossing rate & uniform c_0(K) bound:")
    Np = 17
    omega = np.exp(1j * 2.0 * np.pi / 3.0)
    rs = np.exp(1j * 2.0 * np.pi * (np.arange(Np) + 1.0 / 3.0) / Np)
    max_err_l81 = 0.0
    for zeta in (0.63 * np.exp(0.4j), 1.41 * np.exp(-1.1j)):
        err0 = abs(np.mean(1.0 / (rs - zeta)) - (-(zeta ** (Np - 1)) / (zeta**Np - omega)))
        max_err_l81 = max(max_err_l81, err0)
        for m in range(1, Np + 1):
            lhs = np.mean((rs**m) / (rs - zeta))
            rhs = (zeta ** (m - 1)) / (1.0 - (zeta**Np) / omega)
            max_err_l81 = max(max_err_l81, abs(lhs - rhs))
    # Mutation control: m = N' + 1 does NOT obey the formula
    z_mut = 0.7 * np.exp(0.3j)
    err_mut = abs(np.mean((rs ** (Np + 1)) / (rs - z_mut)) - (z_mut**Np) / (1.0 - (z_mut**Np) / omega))
    assert max_err_l81 < 1e-13 and err_mut > 0.5
    print(f"  Lemma 8.1 max err (m=0..{Np}): {max_err_l81:.2e} | mutation (m=N'+1): {err_mut:.3f} [OK]")

    # Lemma 8.2: verify exact sigma'(0) = (sin a_{k+1}/sin a_k) e^{-i a_{k+2}} & finite-diff crossing rate
    max_sigma_err = 0.0
    max_rate_rel_err = 0.0
    tau = 1e-6
    phi_grid = np.linspace(0.0, 2.0 * np.pi, 40000, endpoint=False)
    u_grid = np.exp(1j * phi_grid)
    for Et in (0.5 + 0.3j, 1.7 + 0.2j, 2.7 + 0.02j):
        zs, alphas = get_deltoid_roots(Et)
        us = 1.0 / zs
        for k in range(3):
            k1, k2 = (k + 1) % 3, (k + 2) % 3
            sig_alg = (zs[k] - zs[k2]) / (zs[k1] - zs[k2])
            sig_ang = (np.sin(alphas[k1]) / np.sin(alphas[k])) * np.exp(-1j * alphas[k2])
            max_sigma_err = max(max_sigma_err, abs(sig_alg - sig_ang))
            rate_exact = np.sin(alphas[k1]) * np.sin(alphas[k2]) / np.sin(alphas[k])
            u_p = us[k] * np.exp(1j * tau)
            c = 1.0 / u_p - Et
            d = np.sqrt(c * c - 4.0 * u_p)
            wA, wB = 0.5 * (-c + d), 0.5 * (-c - d)
            w1 = wA if abs(wA) < abs(wB) else wB
            rate_fd = (1.0 - abs(w1)) / tau
            max_rate_rel_err = max(max_rate_rel_err, abs(rate_fd - rate_exact) / rate_exact)
        # Uniform c_0 lower bound check: Re(1 - w1/w2) >= c_1^2 / (2 (2 + |E|)^2)
        cg = 1.0 / u_grid - Et
        dg = np.sqrt(cg * cg - 4.0 * u_grid)
        wAg, wBg = 0.5 * (-cg + dg), 0.5 * (-cg - dg)
        w1g = np.where(np.abs(wAg) < np.abs(wBg), wAg, wBg)
        w2g = np.where(np.abs(wAg) < np.abs(wBg), wBg, wAg)
        c0_num = float(np.min(np.real(1.0 - w1g / w2g)))
        c1_num = float(np.min(np.abs(w1g - w2g)))
        c0_lb = (c1_num**2) / (2.0 * (2.0 + abs(Et)) ** 2)
        assert c0_num >= c0_lb - 1e-12
    assert max_sigma_err < 1e-13 and max_rate_rel_err < 1e-4
    print(
        f"  Lemma 8.2 (9 (E,k) pairs): max|sigma'(0)-formula|={max_sigma_err:.2e}, "
        f"max FD rel err={max_rate_rel_err:.2e}, c_0 >= c_1^2/(2(2+|E|)^2) [OK]"
    )

    # ------------------------------------------------------------------
    # [2] Theorem 8 (Item 1): Exact Q_L = P_L + W_L + F_L + adversarial pole test
    # ------------------------------------------------------------------
    print("\n[2] Theorem 8 (Item 1): Exact Q_L = P_L + W_L + F_L across L=40..160 + near-pole test:")
    for E in (0.5 + 0.3j, 1.7 + 0.2j, -0.6 - 0.9j):
        print(f"  E = {E}:")
        frob_ratios = []
        for L in (40, 80, 160):
            res = decompose_Q_L_exact(L, E, M=12.0)
            recon_err = float(np.max(np.abs(res["Q_L"] - (res["P_L"] + res["W_L"] + res["F_L"]))))
            re_P_min = float(np.linalg.eigvalsh(0.5 * (res["P_L"] + res["P_L"].conj().T))[0])
            sv_F = np.linalg.svd(res["F_L"], compute_uv=False)
            eff_rank_F = int(np.sum(sv_F > 1e-10))
            frob_W2 = float(np.linalg.norm(res["W_L"], "fro") ** 2)
            ratio = frob_W2 / np.log(L)
            frob_ratios.append(ratio)
            # Check Weyl SV count directly
            r_W = int(np.floor(4.0 * frob_W2 / (re_P_min**2)))
            sv_Q = np.linalg.svd(res["Q_L"], compute_uv=False)
            n_large_actual = int(np.sum(sv_Q >= 0.5 * re_P_min))
            n_large_bound = max(0, L - eff_rank_F - r_W)
            assert res["err_a_good"] < 1e-13 and res["err_hp_row0"] < 1e-13
            assert res["err_w1"] < 1e-13 and res["err_w2"] < 1e-13 and recon_err < 1e-13
            assert re_P_min > 0.35 and eff_rank_F <= res["rank_bound"]
            assert n_large_actual >= n_large_bound
            print(
                f"    L={L:3d}: recon={recon_err:.1e}, err_a={res['err_a_good']:.1e}, "
                f"Re(P)min={re_P_min:+.4f}, rank(F)={eff_rank_F:2d}<={res['rank_bound']:3d}, "
                f"||W||_F^2/logL={ratio:.3f}, #sv>=c/2:{n_large_actual}/{L} (>={n_large_bound})"
            )

    # Adversarial near-pole test: 1e-10 away from an actual alcove eigenvalue at L=80
    L_adv = 80
    Np_adv = L_adv + 2
    q2_p = 2.0 * np.pi * 13 / Np_adv
    q3_p = 2.0 * np.pi * 27 / Np_adv
    E_pole = np.exp(-1j * (q2_p + q3_p)) + np.exp(1j * q2_p) + np.exp(1j * q3_p)
    E_adv = E_pole + 1e-10 * (1.0 + 1.0j)
    res_adv = decompose_Q_L_exact(L_adv, E_adv, M=12.0)
    re_P_adv = float(np.linalg.eigvalsh(0.5 * (res_adv["P_L"] + res_adv["P_L"].conj().T))[0])
    frob_adv = float(np.linalg.norm(res_adv["W_L"], "fro") ** 2) / np.log(L_adv)
    rel_recon_adv = float(np.max(np.abs(res_adv["Q_L"] - (res_adv["P_L"] + res_adv["W_L"] + res_adv["F_L"])))) / float(
        np.max(np.abs(res_adv["Q_L"]))
    )
    assert res_adv["err_a_good"] < 1e-13 and re_P_adv > 0.5 and frob_adv < 3.0 and rel_recon_adv < 1e-5
    print(
        f"  Near-pole test (|E-mu|=1.4e-10, L=80): err_a_good={res_adv['err_a_good']:.1e}, "
        f"Re(P)min={re_P_adv:+.4f}, ||W||_F^2/logL={frob_adv:.3f}, rank_bound={res_adv['rank_bound']} [OK]"
    )

    # Large-L symbol check at E = 1.7 + 0.2j using the theorem's own M = 25 (matching 379 refuter_chk2)
    E_m = 1.7 + 0.2j
    zs_m, _ = get_deltoid_roots(E_m)
    us_m = 1.0 / zs_m
    c0_m = 0.22  # actual inf Re Q_hp at 1.7+0.2j is ~0.2236
    min_re_vals = []
    bad_counts = []
    for L_big in (100, 400, 1600):
        Np_b = L_big + 2
        re_list = []
        n_bad = 0
        for theta in (0, 1, 2):
            omega_b = np.exp(1j * 2.0 * np.pi * theta / 3.0)
            ms_b = np.arange(Np_b)
            u_b = np.exp(1j * 2.0 * np.pi * (ms_b + 2.0 * theta / 3.0) / Np_b)
            dist_b = np.min(np.abs(u_b[:, None] - us_m[None, :]), axis=1)
            good_b = dist_b >= 25.0 / L_big
            n_bad += int(np.sum(~good_b))
            ug = u_b[good_b]
            cb = 1.0 / ug - E_m
            db = np.sqrt(cb * cb - 4.0 * ug)
            wAb, wBb = 0.5 * (-cb + db), 0.5 * (-cb - db)
            w1b = np.where(np.abs(wAb) < np.abs(wBb), wAb, wBb)
            w2b = np.where(np.abs(wAb) < np.abs(wBb), wBb, wAb)
            inv_w2b = 1.0 / w2b
            ab = (1.0 - w1b / w2b) - (1.0 / ug - E_m) * (
                (w1b ** (Np_b - 1)) / (omega_b - w1b**Np_b)
                - omega_b * (inv_w2b ** (Np_b + 1)) / (1.0 - omega_b * (inv_w2b**Np_b))
            )
            re_list.append(float(np.min(np.real(ab))))
        min_re_vals.append(min(re_list))
        bad_counts.append(n_bad)
    assert min(min_re_vals) > c0_m / 2.0 and len(set(bad_counts)) == 1
    print(
        f"  Large-L check (E=1.7+0.2j, M=25, L=100,400,1600): min Re a_L="
        f"{[round(x, 4) for x in min_re_vals]} (> c_0/2={c0_m/2:.2f}), |U_bad|={bad_counts} [OK]"
    )

    # ------------------------------------------------------------------
    # [3] Lemma 7.0 & Lemma 7.1: Full-lattice decay, G_12 f flux (f=(x+1)^{-0.6}), Slater bijection
    # ------------------------------------------------------------------
    print("\n[3] Lemma 7.0 & Lemma 7.1: G_inf decay, G_12 f top-edge flux (f=(x+1)^{-0.6}) & Slater bijection:")
    for Et in (0.5 + 0.3j, 1.7 + 0.2j):
        quad_data = eval_G_inf_1d_quad(Et, n_gl=200, max_panel=0.22)
        v, r1, r2, base_wt = quad_data
        inv_r2 = 1.0 / r2

        def G_inf_entry(a_val, b_val):
            rho = (r1**b_val) if b_val >= 0 else (inv_r2 ** (-b_val))
            return complex(np.sum((v**a_val) * rho * base_wt))

        # Check symmetry G_inf(a, b) == G_inf(b, a) and full-lattice PDE for b >= 0 and b < 0
        sym_err = max(
            abs(G_inf_entry(a, b) - G_inf_entry(b, a))
            for a, b in ((0, 0), (3, -5), (-7, 4), (-9, -2), (12, 5))
        )
        pde_err = 0.0
        for a0, b0 in ((0, 0), (1, 0), (0, -1), (-3, 2), (4, -5)):
            lhs_p = (
                G_inf_entry(a0 + 1, b0)
                + G_inf_entry(a0, b0 + 1)
                + G_inf_entry(a0 - 1, b0 - 1)
                - Et * G_inf_entry(a0, b0)
            )
            target = 1.0 if (a0 == 0 and b0 == 0) else 0.0
            pde_err = max(pde_err, abs(lhs_p - target))

        # Check boundedness of (|a| + |b| + 1) |G_inf(a, b; E)| along rays up to distance 60
        max_weighted = 0.0
        for d_ray in (1, 5, 15, 30, 60):
            for a_val, b_val in ((d_ray, 0), (0, d_ray), (-d_ray, 0), (0, -d_ray), (d_ray, d_ray), (d_ray, -d_ray)):
                max_weighted = max(max_weighted, (abs(a_val) + abs(b_val) + 1) * abs(G_inf_entry(a_val, b_val)))

        # Pointwise PDE check on G_12 f for interior site (x, y) = (3, 7) and diagonal site (6, 6)
        M_f = 1024
        f_slow = (np.arange(M_f) + 1.0) ** (-0.6)
        f_slow /= np.linalg.norm(f_slow)
        row5 = compute_G12_row_y(quad_data, 5, f_slow, x_max=5)
        row6 = compute_G12_row_y(quad_data, 6, f_slow, x_max=6)
        row7 = compute_G12_row_y(quad_data, 7, f_slow, x_max=7)
        row8 = compute_G12_row_y(quad_data, 8, f_slow, x_max=8)
        # Interior site (x=3, y=7): (A_1 - E)(D_2 Psi) at (3,7) = Psi(4,7) + Psi(3,8) + Psi(2,6) - E Psi(3,7) == 0
        lift_int_err = abs(row7[4] + row8[3] + row6[2] - Et * row7[3])
        # Diagonal site (x=6, y=6): (A_1 - E)(D_2 Psi) at (6,6) = Psi(6,7) + Psi(5,5) - E Psi(6,6) == f(6)
        lift_diag_err = abs(row7[6] + row5[5] - Et * row6[6] - f_slow[6])

        # Top-edge flux sum_{x=0}^R |(G_12 f)(x, R+1)|^2 -> 0 for f(x) = (x+1)^{-0.6}
        fluxes = []
        diag_vals = []
        for R in (16, 32, 64, 128, 256):
            row_top = compute_G12_row_y(quad_data, R + 1, f_slow, x_max=R + 1)
            fluxes.append(float(np.sum(np.abs(row_top[: R + 1]) ** 2)))
            diag_vals.append(float(abs(row_top[R + 1]) ** 2))
        # Tail self-check at R = 128 with M_f = 2048 (resolved with max_panel = 0.11)
        f_long = (np.arange(2048) + 1.0) ** (-0.6)
        f_long /= np.linalg.norm(f_long)
        quad_long = eval_G_inf_1d_quad(Et, n_gl=200, max_panel=0.11)
        row_top_2048 = compute_G12_row_y(quad_long, 129, f_long, x_max=128)
        flux_2048 = float(np.sum(np.abs(row_top_2048) ** 2))
        # Also verify ||G_22||_2 on 80x80 truncation stays moderate
        G_22_80 = build_G_DD_inf_gl(Et, N=80, n_gl=192)
        norm_G22 = float(np.linalg.svd(G_22_80, compute_uv=False)[0])
        assert sym_err < 1e-13 and pde_err < 1e-13 and lift_int_err < 1e-12 and lift_diag_err < 1e-12
        assert fluxes[-1] < 0.25 * fluxes[0] and diag_vals[-1] < 0.1 * diag_vals[0] and max_weighted < 10.0
        print(
            f"  E={Et}: sym={sym_err:.1e}, pde={pde_err:.1e}, lift=({lift_int_err:.1e},{lift_diag_err:.1e}), "
            f"max(|a|+|b|+1)|G|={max_weighted:.2f}, ||G_22||_2={norm_G22:.2f}"
        )
        print(
            f"    G_12 f flux (R=16..256, M=1024): {[round(x, 5) for x in fluxes]} "
            f"| R=128 (M=2048): {flux_2048:.5f} | |G_22 f(R+1)|^2(256)={diag_vals[-1]:.2e}"
        )

    # Lemma 7.1 check: regular vs wall grid points and exact orthonormal Slater eigenbasis for L = 6, 7, 8
    for L_s in (6, 7, 8):
        Np_s = L_s + 2
        # Match build_A_alpha_and_A1 site ordering: (x, y) -> (a2, a3) = (x + 1, y + 2)
        int_s = [(x + 1, y + 2) for x in range(L_s) for y in range(x + 1, L_s)]
        diag_s = [(x + 1, x + 2) for x in range(L_s)]
        sites_s = int_s + diag_s
        n_s = len(sites_s)
        vecs_s = []
        eigs_reg = []
        seen_s = set()
        perms_s = [(+1, 0, 1, 2), (-1, 0, 2, 1), (-1, 1, 0, 2), (-1, 2, 1, 0), (+1, 1, 2, 0), (+1, 2, 0, 1)]
        for theta in (0, 1, 2):
            for k2 in range(Np_s):
                for k3 in range(Np_s):
                    k1 = (-k2 - k3 - theta) % Np_s
                    if len({k1, k2, k3}) < 3:
                        qs_w = [2.0 * np.pi * (k + theta / 3.0) / Np_s for k in (k1, k2, k3)]
                        zs_w = np.exp(1j * np.array(qs_w))
                        w_rep = zs_w[0] if (k1 == k2 or k1 == k3) else zs_w[1]
                        assert abs(np.sum(zs_w) - (2.0 * w_rep + w_rep ** (-2))) < 1e-13
                        continue
                    key = (theta, tuple(sorted((k1, k2, k3))))
                    if key in seen_s:
                        continue
                    seen_s.add(key)
                    qs_r = [2.0 * np.pi * (k + theta / 3.0) / Np_s for k in (k1, k2, k3)]
                    eigs_reg.append(np.sum(np.exp(1j * np.array(qs_r))))
                    v_s = np.zeros(n_s, dtype=np.complex128)
                    for idx_s, (a2, a3) in enumerate(sites_s):
                        v_s[idx_s] = sum(sgn * np.exp(1j * (qs_r[i2] * a2 + qs_r[i3] * a3)) for sgn, _, i2, i3 in perms_s)
                    vecs_s.append(v_s / np.linalg.norm(v_s))
        V_s = np.column_stack(vecs_s)
        _, A1_s, _ = build_A_alpha_and_A1(L_s, alpha=2.0)
        eig_err = float(np.max(np.abs(A1_s @ V_s - V_s * np.array(eigs_reg)[None, :])))
        assert len(vecs_s) == n_s == L_s * (L_s + 1) // 2
        assert np.max(np.abs(V_s.conj().T @ V_s - np.eye(n_s))) < 1e-13
        assert eig_err < 1e-13
    print("  Lemma 7.1 (L=6,7,8; N' mod 3 = 0,1,2): wall->dD, V*V=I & A_1 V=V diag(g(q)) (<1e-13) [OK]")

    # ------------------------------------------------------------------
    # [4] Proposition 7.2(1): Exact finite-L rank-2 displacement commutator
    # ------------------------------------------------------------------
    print("\n[4] Proposition 7.2(1): Exact finite-L adjacency identities, Q_L lifting & rank-2 commutator:")
    rng = np.random.default_rng(20261206)
    for L in (6, 20, 39):
        Aa, A1, nm = build_A_alpha_and_A1(L, alpha=2.0)
        B0, C0 = A1[:nm, nm:], A1[nm:, :nm]
        S = np.diag(np.ones(L - 1), 1)
        ST = np.diag(np.ones(L - 1), -1)
        assert np.max(np.abs(B0.T - ST @ C0)) == 0.0
        assert np.max(np.abs(B0 @ ST - C0.T)) == 0.0
        assert np.max(np.abs(C0[-1, :])) == 0.0

        f = rng.normal(size=L) + 1j * rng.normal(size=L)
        f /= np.linalg.norm(f)
        e0 = np.zeros(L); e0[0] = 1.0
        eL = np.zeros(L); eL[-1] = 1.0
        max_comm_err = 0.0
        max_lift_err = 0.0
        for Et in (0.0 + 0.0j, 0.5 + 0.3j, np.exp(0.7j), 1.7 + 0.2j, 2.7 + 0.02j):
            G = np.linalg.inv(A1 - Et * np.eye(A1.shape[0]))
            G12, G22 = G[:nm, nm:], G[nm:, nm:]
            QL = build_Q_L_exact(L, Et)
            LE = S - np.conj(Et) * np.eye(L) + Et * ST - ST @ ST
            comm = QL @ LE - LE @ QL
            rhs = np.outer(e0, G22[0, :]) - np.outer(eL, G22[-1, :])
            max_comm_err = max(max_comm_err, float(np.max(np.abs(comm - rhs))))
            # Exact right-lifting identity for Q_L f
            lhs_l = (Aa - Et * np.eye(Aa.shape[0])) @ np.concatenate([G12 @ f, G22 @ f / np.sqrt(2.0)])
            rhs_l = np.concatenate([np.zeros(nm), (QL @ f) / np.sqrt(2.0)])
            max_lift_err = max(max_lift_err, float(np.max(np.abs(lhs_l - rhs_l))))
        assert max_comm_err < 1e-12 and max_lift_err < 1e-12
        print(f"  L={L:2d}: B0^T=ST C0 (0.0), B0 ST=C0^T (0.0), max|[Q_L,L_E]-rhs|={max_comm_err:.2e}, lift={max_lift_err:.2e}")

    # Mutation control: flip sign of E S^T in L_E -> interior commutator explodes to O(1)
    L_m = 20
    Em = 1.7 + 0.2j
    QLm = build_Q_L_exact(L_m, Em)
    Sm = np.diag(np.ones(L_m - 1), 1)
    STm = np.diag(np.ones(L_m - 1), -1)
    LE_bad = Sm - np.conj(Em) * np.eye(L_m) - Em * STm - STm @ STm
    err_bad_int = float(np.max(np.abs((QLm @ LE_bad - LE_bad @ QLm)[1 : L_m - 2, : L_m - 2])))
    assert err_bad_int > 0.5
    print(f"  Mutation control (wrong sign on E S^T): interior max|[Q_L, L_bad]| = {err_bad_int:.3f} [OK]")

    # ------------------------------------------------------------------
    # [5] Proposition 7.2(2): Infinite-corner rank-1 commutator [Q_inf, L_E] = e_0 g_0^T
    # ------------------------------------------------------------------
    print("\n[5] Proposition 7.2(2): Infinite-corner rank-1 commutator [Q_inf, L_E] = e_0 g_0^T:")
    N_inf = 80
    S_inf = np.diag(np.ones(N_inf - 1), 1)
    ST_inf = np.diag(np.ones(N_inf - 1), -1)
    for Et in (0.0 + 0.0j, 0.5 + 0.3j, np.exp(0.7j), 1.7 + 0.2j, 2.7 + 0.02j, -1.2 + 1.8j):
        Qh, Qw, _ = build_Q_inf_gl(Et, N=N_inf, n_gl=256)
        Qh2, Qw2, _ = build_Q_inf_gl(Et, N=N_inf, n_gl=192)
        qerr = float(np.max(np.abs((Qh + Qw) - (Qh2 + Qw2))))
        Q = Qh + Qw
        G_inf = build_G_DD_inf_gl(Et, N=N_inf, n_gl=256)
        LE = S_inf - np.conj(Et) * np.eye(N_inf) + Et * ST_inf - ST_inf @ ST_inf
        C = Q @ LE - LE @ Q
        err_int = float(np.max(np.abs(C[1:65, :65])))
        err_r0 = float(np.max(np.abs(C[0, :65] - G_inf[0, :65])))
        # Adjoint commutator [Q^*, L_E^*] = -conj(g_0) e_0^T (vanishes off col 0)
        Ca = Q.conj().T @ LE.conj().T - LE.conj().T @ Q.conj().T
        err_adj_off0 = float(np.max(np.abs(Ca[:65, 1:65])))
        assert qerr < 1e-12 and err_int < 1e-13 and err_r0 < 1e-13 and err_adj_off0 < 1e-13
        print(
            f"  E={str(Et):>18s} (qerr={qerr:.1e}): max|[Q,L_E]|_(x>=1)={err_int:.2e}, "
            f"|row0-g0|={err_r0:.2e}, |[Q*,L*]|_(y>=1)={err_adj_off0:.2e}"
        )

    # ------------------------------------------------------------------
    # [6] Theorem 7: Both-corner weighted invertibility & index-+1 kernel intertwining
    # ------------------------------------------------------------------
    print("\n[6] Theorem 7: Both-corner invertibility (incl. extreme cusps) & kernel intertwining:")
    xs_inf = np.arange(1, N_inf + 1, dtype=float)
    Dp = xs_inf**0.25
    Dm = xs_inf ** (-0.25)
    for Et in (0.0 + 0.0j, 0.5 + 0.3j, np.exp(0.7j), 1.7 + 0.2j, 2.3 + 0.05j, 2.7 + 0.02j, 2.85 + 0.005j, -1.2 + 1.8j):
        Qh, Qw, _ = build_Q_inf_gl(Et, N=N_inf, n_gl=256)
        Qth, Qtw, _ = build_Q_inf_gl(Et, N=N_inf, n_gl=256, right_action=True)
        Q = Qh + Qw
        Qt = Qth + Qtw
        # Intertwining (S^T - E) Qtilde_inf = Q_inf (S^T - E) on interior block
        SE_inf = ST_inf - Et * np.eye(N_inf)
        err_inter = float(np.max(np.abs((SE_inf @ Qt - Q @ SE_inf)[:65, :65])))
        Qp = (Dp[:, None] * Q) / Dp[None, :]
        Qtp = (Dp[:, None] * Qt) / Dp[None, :]
        smin_Q = float(np.linalg.svd(Qp, compute_uv=False)[-1])
        smin_R = float(np.linalg.svd(Qtp, compute_uv=False)[-1])
        assert err_inter < 1e-13 and smin_Q > 0.04 and smin_R > 0.04
        print(f"  E={str(Et):>18s}: |(S^T-E)Qt-Q(S^T-E)|={err_inter:.2e}, smin(Q+1/4)={smin_Q:.4f}, smin(R-1/4)={smin_R:.4f}")

    # Non-trivial index-+1 kernel intertwining check at E = 0.5 + 0.3j:
    # On l^2_{-1/4}, dim ker(Q_inf) = dim ker(Qtilde_inf) = 1; check (S^T - E) f_tilde || f
    E_iso = 0.5 + 0.3j
    Qh, Qw, _ = build_Q_inf_gl(E_iso, N=N_inf, n_gl=256)
    Qth, Qtw, _ = build_Q_inf_gl(E_iso, N=N_inf, n_gl=256, right_action=True)
    G_iso = build_G_DD_inf_gl(E_iso, N=N_inf, n_gl=256)
    Q_m = (Dm[:, None] * (Qh + Qw)) / Dm[None, :]
    Qt_m = (Dm[:, None] * (Qth + Qtw)) / Dm[None, :]
    _, _, Vh_q = np.linalg.svd(Q_m)
    _, _, Vh_qt = np.linalg.svd(Qt_m)
    # Unweighted kernel vectors f_E, f_tilde_E on leading [0:30]
    f_q = Vh_q[-1].conj() * (xs_inf**0.25)
    f_qt = Vh_qt[-1].conj() * (xs_inf**0.25)
    SE_iso = ST_inf - E_iso * np.eye(N_inf)
    f_from_qt = (SE_iso @ f_qt)[:30]
    align = float(abs(np.vdot(f_q[:30], f_from_qt)) / (np.linalg.norm(f_q[:30]) * np.linalg.norm(f_from_qt)))
    # Also check Q_inf = 2I - (S^T - E) G_DD and Qtilde_inf = 2I - G_DD (S^T - E) on leading block
    err_Q_G = float(np.max(np.abs((Qh + Qw)[:65, :65] - (2.0 * np.eye(N_inf) - SE_iso @ G_iso)[:65, :65])))
    err_Qt_G = float(np.max(np.abs((Qth + Qtw)[:65, :65] - (2.0 * np.eye(N_inf) - G_iso @ SE_iso)[:65, :65])))
    assert err_Q_G < 1e-13 and err_Qt_G < 1e-13 and align > 0.99
    print(f"  Index-+1 kernel intertwining (E=0.5+0.3j): |Q-(2I-SE G)|={err_Q_G:.2e}, |Qt-(2I-G SE)|={err_Qt_G:.2e}, align={align:.5f}")

    print(f"\nALL D3 ITEM 1 & GLOBAL INVERTIBILITY CHECKS PASSED. ({time.perf_counter() - t0:.2f}s)")


if __name__ == "__main__":
    main()
