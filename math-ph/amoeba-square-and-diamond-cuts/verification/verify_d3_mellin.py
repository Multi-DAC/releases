r"""Verification of OQP M17 D3 Item 2 (v1.1): Exact Toeplitz-Mellin Symbol of Both Corners
(Q_inf(E) and R(E) = Qtilde_inf(E)^T), Non-Fredholmness on Unweighted l^2, Full Invertibility
for alpha in [1, 2), and Weighted Index-0 Restoration for alpha = 2, gamma in (0, 1/2).

Checks performed (run under `OPENBLAS_NUM_THREADS=1 python -I -W error verify_d3_mellin.py`):
  [1] Exact closed-form middle half-plane symbol Q_hp(u; E) = 1 - w1(u)/w2(u) and 2D alcove check:
      - Strict accretivity Re Q_hp(u; E) >= c_0(E) > 0 on T; bottom-left 8x8 of 2D alcove Q_L(E_L)
        converges to 1D Q_inf(E) = Q_hp + Q_walls as L grows (L = 80, 160, 320).
  [2] Exact 1D wall reduction, row x = 0 identity (G_wedge(0,1;.) = 0), and shifted Cauchy remainder:
      - Verifies |Q_walls^(inf)(x, y) - sum K_{l,j}(x, y)| = O(1/(x+y+1)^2) for all x, y >= 0,
        including row x = 0, column y = 0, and interior rays up to (640, 832).
  [3] Exact 3x3 Mellin symbol Sigma(z; E), pure-angle diagonal reduction, charpoly, and exact winding:
      - D(z)^{-1} Sigma(z; E) D(z) = (1/cosh(pi z)) diag(2 sin alpha_k) R(alpha; z) (< 1e-13).
      - det(lam I - Sigma(z; E)) = lam(lam^2 - A lam + A) + i B tanh(pi z) (lam - 1)(lam - 2) (< 1e-12).
      - Exact winding wind(+g) = 0, wind(-g) = +1.
  [4] Unweighted non-Fredholmness at alpha = 2, ker Sigma(0; E) mode in Q_160, and D_gamma Q_inf sweep:
      - Smallest right singular vector of finite Q_160 has >95% overlap with ker Sigma(0; E).
      - smin(D_gamma Q_inf[:n,:n] D_{-gamma}) decays at gamma = -0.25 and 0, stabilizes at +0.25.
  [5] Two-sided determinant-preserving weight W_gamma = diag(((x+1)/(L-x))^gamma) on finite Q_L(E)
      AND interior deltoid grid sweep of D_{+0.25} Q_inf[:64,:64] D_{-0.25} (110 points, margin 0.08).
  [6] Exact top-right corner R(E) = Qtilde_inf(E)^T, direct right-corner lifting, Sigma_tilde charpoly
      at |E| < 1, |E| = 1, |E| > 1, and general-alpha (alpha = 1.5) adjoint lifting identity.
"""

import os
import time
import numpy as np
from numpy.polynomial.legendre import leggauss


def get_deltoid_roots(E):
    """Return the 3 roots z_0, z_1, z_2 on T of z^3 - E z^2 + Ebar z - 1 = 0 in CCW order,
    together with their inscribed triangle angles alpha_0, alpha_1, alpha_2 (sum = pi)."""
    zs = np.roots([1.0, -E, np.conj(E), -1.0])
    zs = zs[np.argsort(np.angle(zs) % (2.0 * np.pi))]
    assert np.max(np.abs(np.abs(zs) - 1.0)) < 1e-10, f"E={E} not in int(D)"
    angs = np.angle(zs) % (2.0 * np.pi)
    alphas = np.array([
        0.5 * ((angs[2] - angs[1]) % (2.0 * np.pi)),
        0.5 * ((angs[0] - angs[2]) % (2.0 * np.pi)),
        0.5 * ((angs[1] - angs[0]) % (2.0 * np.pi)),
    ])
    assert abs(np.sum(alphas) - np.pi) < 1e-12
    return zs, alphas


def build_sigma_raw(E, z_val, right_action=False):
    """Exact 3x3 Mellin symbol Sigma(z; E) [or Sigma_tilde(z; E) if right_action=True]."""
    zs, alphas = get_deltoid_roots(E)
    S = np.zeros((3, 3), dtype=np.complex128)
    ch = np.cosh(np.pi * z_val)
    for k in range(3):
        ak = alphas[k]
        S[k, k] = 2.0 * np.sin(ak) * np.cosh(np.pi * z_val - 1j * (0.5 * np.pi - ak)) / ch
    for j in range(3):
        zj = zs[j]
        for k in range(3):
            if k == j:
                continue
            l = 3 - j - k
            zk, zl = zs[k], zs[l]
            mu = 1j * (zl - zj) / (zk - zl)
            if not right_action:
                H0 = -(zj + zk) * (zj**2) * (zj - zk) / zl
            else:
                # Polynomial in (zj, zk, zl); well-defined even on |E| = 1 where E - zj = 0!
                H0 = -(zk + zl) * (zj**2) * (zj - zk) / zl
            beta = -1j if mu.real < 0 else +1j
            lam = (zk - zj) / (zk - zl)
            log_lam = np.log(abs(lam)) + 1j * np.angle(lam)
            S[l, j] = (H0 / (2.0 * beta * ch)) * np.exp((-0.5 + 1j * z_val) * log_lam)
    return S, zs, alphas


def build_sigma_pure_angle(alphas, z_val):
    """Pure-angle reduced matrix D(z)^{-1} Sigma(z; E) D(z)."""
    w = z_val + 0.5j
    ch = np.cosh(np.pi * z_val)
    M = np.zeros((3, 3), dtype=np.complex128)
    for k in range(3):
        M[k, k] = -2.0 * np.sin(alphas[k]) * np.cosh(np.pi * w + 1j * alphas[k])
    for j in range(3):
        for k in range(3):
            if k == j:
                continue
            l = 3 - j - k
            sgn = -1.0 if k == (j + 1) % 3 else +1.0
            M[l, j] = -np.sin(2.0 * alphas[l]) * np.exp(sgn * alphas[k] * w)
    return M / ch


def piecewise_arc_quad(angles_sorted, n_gl=128):
    """Piecewise Gauss-Legendre quadrature over the 3 smooth arcs between sorted angles on [0, 2pi)."""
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


def build_Q_inf_gl(E, N, n_gl=96, right_action=False):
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

    # Toeplitz entries q_n for n in [-(N-1), N-1]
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
    """Exact finite-L Q_L(E) via 6-term Method of Images on A_2 Weyl alcove (C = 0)."""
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
            a_raw = (xs + 1 - z2) - (0 - z1)
            b_raw = (xs + 2 - z3) - (0 - z1)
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


def pick_far_E(E0, r, L):
    """Pick E_L in B(E0, r) maximizing distance to Sq_-^(L+1) alcove eigenvalues."""
    Np = L + 2
    eigs = []
    for theta in (0, 1, 2):
        k2 = np.arange(Np)[:, None]
        k3 = np.arange(Np)[None, :]
        k1 = (-k2 - k3 - theta) % Np
        q1 = 2.0 * np.pi * (k1 + theta / 3.0) / Np
        q2 = 2.0 * np.pi * (k2 + theta / 3.0) / Np
        q3 = 2.0 * np.pi * (k3 + theta / 3.0) / Np
        eigs.append((np.exp(1j * q1) + np.exp(1j * q2) + np.exp(1j * q3)).ravel())
    poles = np.concatenate(eigs)
    near = poles[np.abs(poles - E0) < r + 0.25]
    rs = np.linspace(0.0, r, 15)
    ts = np.linspace(0.0, 2.0 * np.pi, 36, endpoint=False)
    cands = np.array([E0] + [E0 + rr * np.exp(1j * tt) for rr in rs[1:] for tt in ts])
    dists = np.min(np.abs(cands[:, None] - near[None, :]), axis=1)
    best = int(np.argmax(dists))
    return cands[best], float(dists[best])


def main():
    t0 = time.perf_counter()
    print("=" * 78)
    print("M17 D3 Item 2 (v1.1) - Exact Toeplitz-Mellin Symbol, Both Corners & Weights")
    print(f"OPENBLAS_NUM_THREADS={os.environ.get('OPENBLAS_NUM_THREADS', 'unset')}")
    print("=" * 78)

    # ------------------------------------------------------------------
    # [1] Middle symbol Q_hp(u; E) = 1 - w1/w2 & 2D alcove convergence
    # ------------------------------------------------------------------
    print("\n[1] Middle symbol Q_hp(u; E) = 1 - w1/w2 & 2D alcove Q_L -> Q_inf convergence:")
    for E in (0.0 + 0.0j, 0.5 + 0.3j, 1.7 + 0.2j, 2.3 + 0.05j, -0.6 - 0.9j, -1.08 + 1.88j):
        Q_hp, Q_w, q_sym = build_Q_inf_gl(E, N=40, n_gl=64)
        min_re_sym = float(np.min(np.real(q_sym)))
        min_re_op = float(np.linalg.eigvalsh(0.5 * (Q_hp + Q_hp.conj().T))[0])
        assert min_re_sym > 0.0 and min_re_op >= min_re_sym - 1e-6
        print(f"  E={str(E):>13s}: min_T Re(Q_hp_sym)={min_re_sym:+.5f}, min eig(Re Q_hp_40)={min_re_op:+.5f}")

    for E0 in (0.5 + 0.3j, 1.7 + 0.2j, -0.6 - 0.9j):
        errs = []
        for L in (80, 160, 320):
            EL, _ = pick_far_E(E0, 0.05, L)
            QL_bl = build_Q_L_exact(L, EL)[:8, :8]
            Qh_bl, Qw_bl, _ = build_Q_inf_gl(EL, N=8, n_gl=64)
            errs.append(float(np.max(np.abs(QL_bl - (Qh_bl + Qw_bl)))))
        assert errs[-1] < 2e-3
        print(f"  2D alcove Q_L[:8,:8] vs 1D Q_inf at E0={str(E0):>11s}: L=80:{errs[0]:.2e}, L=160:{errs[1]:.2e}, L=320:{errs[2]:.2e}")

    # ------------------------------------------------------------------
    # [2] Row x=0 exactness & shifted O(1/(x+y+1)^2) Cauchy remainder (all x,y >= 0)
    # ------------------------------------------------------------------
    print("\n[2] Exact 1D wall reduction, row x=0 identity, and shifted Cauchy remainder (incl. x=0, y=0):")
    E = 0.5 + 0.3j
    zs, alphas = get_deltoid_roots(E)
    us = 1.0 / zs
    thetas, wts = piecewise_arc_quad(np.sort(np.angle(zs) % (2.0 * np.pi)), n_gl=160)
    u_q = np.exp(1j * thetas)
    c_w = u_q - E
    d_w = np.sqrt(c_w**2 - 4.0 / u_q)
    rAw = 0.5 * (-c_w + d_w)
    rBw = 0.5 * (-c_w - d_w)
    r1w = np.where(np.abs(rAw) < np.abs(rBw), rAw, rBw)
    r2w = np.where(np.abs(rAw) < np.abs(rBw), rBw, rAw)

    def eval_G_inf(a, b):
        if b >= 0:
            return np.sum(wts * (u_q**a) * (r1w**b) / (r1w - r2w))
        elif a >= 0:
            return np.sum(wts * (u_q**b) * (r1w**a) / (r1w - r2w))
        return np.sum(wts * (u_q**a) * (r2w**b) / (r1w - r2w))

    def G_wedge(x, y, xp, yp):
        perms = [
            (+1, (0, xp, yp)), (-1, (0, yp, xp)), (-1, (xp, 0, yp)),
            (-1, (yp, xp, 0)), (+1, (yp, 0, xp)), (+1, (xp, yp, 0)),
        ]
        tot = 0.0j
        for sgn, (z1, z2, z3) in perms:
            tot += sgn * eval_G_inf((x - z2) + z1, (y - z3) + z1)
        return tot

    Qh_10, Qw_10, _ = build_Q_inf_gl(E, N=10, n_gl=128)
    Q_1d_10 = Qh_10 + Qw_10
    max_wall_zero = 0.0
    max_row0_err = 0.0
    for xp in range(5):
        max_wall_zero = max(max_wall_zero, abs(G_wedge(0, 1, xp + 1, xp + 2)))
        q_dir0 = (2.0 if xp == 0 else 0.0) + E * G_wedge(1, 2, xp + 1, xp + 2)
        max_row0_err = max(max_row0_err, abs(q_dir0 - Q_1d_10[0, xp]))
    assert max_wall_zero < 1e-13 and max_row0_err < 1e-13
    print(f"  Row x=0 (piecewise GL): max |G_wedge(0,1;.)|={max_wall_zero:.2e}, max |Q_direct[0,:] - Q_1d[0,:]|={max_row0_err:.2e}")

    Fw = -(u_q**2) * r1w + (u_q**3) * (r1w**3) - (u_q**4) * (r1w**2) + (u_q**3)
    Hw = (u_q + r1w) * Fw / (r1w - r2w)

    def cauchy6_shifted(x, y):
        val = 0.0j
        for j in range(3):
            zj = zs[j]
            for k in range(3):
                if k == j:
                    continue
                l = 3 - j - k
                zk, zl = zs[k], zs[l]
                mu = 1j * (zl - zj) / (zk - zl)
                H0 = -(zj + zk) * (zj**2) * (zj - zk) / zl
                alpha, beta = (-(1j + mu), -1j) if mu.real < 0 else (+(1j + mu), +1j)
                val += (us[l] ** x) * (zj**y) * (H0 / (2.0 * np.pi)) / (alpha * (x + 1) + beta * (y + 1))
        return val

    test_pts = [(0, 40), (0, 160), (40, 0), (160, 0), (40, 52), (160, 208), (640, 832)]
    scaled_rem = []
    for x, y in test_pts:
        q_ex = np.sum(wts * ((u_q * r1w) ** x) * (u_q**y) * Hw)
        rem = abs(q_ex - cauchy6_shifted(x, y))
        c_bound = rem * ((x + y + 1) ** 2)
        scaled_rem.append(c_bound)
        print(f"  Shifted Cauchy rem at ({x:3d},{y:3d}): |rem|={rem:.3e}, (x+y+1)^2*|rem|={c_bound:.4f}")
    assert max(scaled_rem) < 10.0

    # ------------------------------------------------------------------
    # [3] Exact 3x3 Mellin symbol, diagonal reduction, charpoly & winding
    # ------------------------------------------------------------------
    print("\n[3] Exact 3x3 Mellin symbol, diagonal reduction, charpoly, and winding:")
    rng = np.random.default_rng(20261206)
    max_diag_err = 0.0
    max_poly_err = 0.0
    max_det_err = 0.0
    for E_t in (0.0 + 0.0j, 0.5 + 0.3j, 1.7 + 0.2j, 2.5 + 0.05j, -0.6 - 0.9j, -1.08 + 1.88j):
        for _ in range(5):
            zv = rng.uniform(-3.0, 3.0) + 1j * rng.uniform(-0.45, 0.45)
            lam = rng.uniform(-3.0, 3.0) + 1j * rng.uniform(-3.0, 3.0)
            S_raw, zt, al = build_sigma_raw(E_t, zv)
            Ls = 2.0 * np.sin(al)
            D_z = np.diag((zt ** (-2)) * (Ls ** (-0.5 + 1j * zv)))
            S_red = np.linalg.inv(D_z) @ S_raw @ D_z
            S_pure = build_sigma_pure_angle(al, zv)
            max_diag_err = max(max_diag_err, float(np.max(np.abs(S_red - S_pure))))

            A = 2.0 * float(np.sum(np.sin(al) ** 2))
            B = 4.0 * float(np.prod(np.sin(al)))
            cp_num = np.linalg.det(lam * np.eye(3) - S_raw)
            cp_ex = lam * (lam**2 - A * lam + A) + 1j * B * np.tanh(np.pi * zv) * (lam - 1.0) * (lam - 2.0)
            max_poly_err = max(max_poly_err, abs(cp_num - cp_ex))
            max_det_err = max(max_det_err, abs(np.linalg.det(S_raw) - (-2j * B * np.tanh(np.pi * zv))))
    assert max_diag_err < 1e-13 and max_poly_err < 1e-12 and max_det_err < 1e-13
    print(f"  Max diagonal-reduction err: {max_diag_err:.2e}")
    print(f"  Max charpoly identity err : {max_poly_err:.2e}")
    print(f"  Max exact det identity err: {max_det_err:.2e}")

    xis_w = np.linspace(-10.0, 10.0, 4001)
    for E_t in (0.0 + 0.0j, 0.5 + 0.3j, 1.7 + 0.2j):
        _, al = get_deltoid_roots(E_t)
        g_small = 0.5 * min(float(np.min(al)), float(np.min(np.pi - al))) / np.pi
        for sgn, expected_w in ((+1.0, 0.0), (-1.0, +1.0)):
            g = sgn * g_small
            zs_w = xis_w + 1j * g
            num = np.sinh(np.pi * zs_w) * (np.cosh(np.pi * zs_w) ** 2)
            den = np.sinh(np.pi * zs_w + 1j * al[0]) * np.sinh(np.pi * zs_w + 1j * al[1]) * np.sinh(np.pi * zs_w + 1j * al[2])
            ang = np.unwrap(np.angle(num / den))
            wind = float((ang[-1] - ang[0]) / (2.0 * np.pi))
            assert abs(wind - expected_w) < 1e-3
        print(f"  E={str(E_t):>11s} (g_small={g_small:.4f}): wind(+g)=0.000, wind(-g)=+1.000 [OK]")

    # ------------------------------------------------------------------
    # [4] ker Sigma(0; E) mode in Q_160 & D_gamma Q_inf[:n,:n] D_{-gamma} sweep
    # ------------------------------------------------------------------
    print("\n[4] Finite Q_160 ker Sigma(0) overlap & D_gamma Q_inf[:n,:n] D_{-gamma} sweep:")
    for E_t in (0.5 + 0.3j, 1.7 + 0.2j):
        QL = build_Q_L_exact(160, E_t)
        _, svL, VhL = np.linalg.svd(QL)
        vL = VhL[-1].conj()
        S0, zL, _ = build_sigma_raw(E_t, 0.0)
        uL = 1.0 / zL
        _, sv0, Vh0 = np.linalg.svd(S0)
        assert sv0[-1] < 1e-13
        v0 = Vh0[-1].conj()
        xsL = np.arange(1, 160, dtype=float)
        amps = np.array([np.sum(np.conj(uL[k] ** xsL) * (xsL ** -0.5) * vL[1:]) for k in range(3)])
        amps /= np.linalg.norm(amps)
        ov = float(abs(np.vdot(amps, v0)))
        assert ov > 0.95
        print(f"  E={str(E_t):>11s}: smin(Q_160)={svL[-1]:.5f}, |<amps(Q_160), ker Sigma(0)>|={ov:.5f}")

    Qh_256, Qw_256, _ = build_Q_inf_gl(0.5 + 0.3j, N=256, n_gl=192)
    Q_inf_256 = Qh_256 + Qw_256
    for gamma in (-0.25, 0.0, +0.25):
        svals = []
        for n in (64, 128, 256):
            w = (np.arange(1, n + 1, dtype=float)) ** gamma
            sv = float(np.linalg.svd((w[:, None] * Q_inf_256[:n, :n]) / w[None, :], compute_uv=False)[-1])
            svals.append(sv)
        if gamma < 0:
            assert svals[2] < 0.75 * svals[0]
        elif gamma > 0:
            assert svals[2] > 0.90 * svals[0] and svals[2] > 0.65
        print(f"  D_{gamma:+.2f} Q_inf[:n,:n] D_{-gamma:+.2f} (E=0.5+0.3j): n=64:{svals[0]:.4f}, n=128:{svals[1]:.4f}, n=256:{svals[2]:.4f}")

    # ------------------------------------------------------------------
    # [5] Two-sided weight W_{+0.25} on finite Q_L & 110-pt interior grid on Q_inf
    # ------------------------------------------------------------------
    print("\n[5] Two-sided W_{+0.25} Q_L(E_L) W_{-0.25} (L=20..240) & 110-pt interior grid on Q_inf:")
    for E0 in (0.5 + 0.3j, 1.7 + 0.2j, -0.6 - 0.9j):
        print(f"  E0 = {E0}:")
        for L in (20, 40, 80, 160, 240):
            EL, dist = pick_far_E(E0, 0.05, L)
            QL = build_Q_L_exact(L, EL)
            xs = np.arange(1, L + 1, dtype=float)
            wL = (xs / (L + 1.0 - xs)) ** 0.25  # == ((x+1)/(L-x))^{1/4} for x = 0..L-1
            QLw = (wL[:, None] * QL) / wL[None, :]
            _, ld0 = np.linalg.slogdet(QL)
            _, ldw = np.linalg.slogdet(QLw)
            assert abs(ld0 - ldw) < 1e-10
            sv0 = np.linalg.svd(QL, compute_uv=False)
            svw = np.linalg.svd(QLw, compute_uv=False)
            assert svw[-1] > sv0[-1]
            print(
                f"    L={L:3d} (dist*L={dist*L:.2f}): unw={sv0[-1]:.4f} | "
                f"w(+0.25)={svw[-1]:.4f} (s2={svw[-2]:.4f}, |dlogdet|={abs(ld0-ldw):.1e})"
            )

    # Full 110-point interior deltoid grid (margin 0.08) on D_{+0.25} Q_inf[:64,:64] D_{-0.25}
    ts_b = np.linspace(0.0, 2.0 * np.pi, 2000, endpoint=False)
    bdy = 2.0 * np.exp(1j * ts_b) + np.exp(-2j * ts_b)
    grid_E = []
    for gx in np.linspace(-1.5, 3.0, 22):
        for gy in np.linspace(-2.5, 2.5, 24):
            Eg = gx + 1j * gy
            if np.min(np.abs(bdy - Eg)) >= 0.08:
                rz = np.roots([1.0, -Eg, np.conj(Eg), -1.0])
                if np.max(np.abs(np.abs(rz) - 1.0)) < 1e-8:
                    grid_E.append(Eg)
    w64 = (np.arange(1, 65, dtype=float)) ** 0.25
    grid_smin = []
    for Eg in grid_E:
        Qh_g, Qw_g, _ = build_Q_inf_gl(Eg, N=64, n_gl=64)
        Qg = Qh_g + Qw_g
        grid_smin.append(float(np.linalg.svd((w64[:, None] * Qg) / w64[None, :], compute_uv=False)[-1]))
    grid_smin = np.array(grid_smin)
    assert len(grid_E) == 110 and grid_smin.min() > 0.35
    print(f"  110-pt interior grid D_{{+0.25}} Q_inf[:64,:64] D_{{-0.25}}: min={grid_smin.min():.4f}, median={np.median(grid_smin):.4f}, max={grid_smin.max():.4f}")

    # ------------------------------------------------------------------
    # [6] Top-right corner R(E) = Qtilde_inf(E)^T, lifting & general-alpha lifting
    # ------------------------------------------------------------------
    print("\n[6] Top-right corner R(E) = Qtilde_inf(E)^T (|E|<1, |E|=1, |E|>1) & general-alpha lifting:")
    L_chk = 16
    Ap, A1, nm = build_A_alpha_and_A1(L_chk, alpha=2.0)
    n_chk = Ap.shape[0]
    I_n = np.eye(n_chk, dtype=np.complex128)
    J_L = np.eye(L_chk)[::-1]
    rng6 = np.random.default_rng(7)
    v_chk = rng6.normal(size=L_chk) + 1j * rng6.normal(size=L_chk)

    for lbl, Et in (("|E|<1", 0.5 + 0.3j), ("|E|=1", np.exp(1j * 0.7)), ("|E|>1", 1.7 + 0.2j)):
        G = np.linalg.inv(A1 - Et * I_n)
        G21, G22 = G[nm:, :nm], G[nm:, nm:]
        SE = A1[nm:, nm:] - Et * np.eye(L_chk)
        QL = 2.0 * np.eye(L_chk) - SE @ G22
        Qtilde = 2.0 * np.eye(L_chk) - G22 @ SE
        RL = J_L @ QL @ J_L
        err_rt = float(np.max(np.abs(RL - Qtilde.T)))

        # Direct right-corner lifting: (Ap^T - E) [G21^T v; G22^T v / sqrt(2)] = [0; RL v / sqrt(2)]
        Psi_R = np.concatenate([G21.T @ v_chk, (G22.T @ v_chk) / np.sqrt(2.0)])
        err_liftR = float(np.max(np.abs((Ap.T - Et * I_n) @ Psi_R - np.concatenate([np.zeros(nm), (RL @ v_chk) / np.sqrt(2.0)]))))

        # Sigma_tilde charpoly check at z = 0.3 + 0.25j
        zv = 0.3 + 0.25j
        St, _, al_t = build_sigma_raw(Et, zv, right_action=True)
        At = 2.0 * float(np.sum(np.sin(al_t) ** 2))
        Bt = 4.0 * float(np.prod(np.sin(al_t)))
        lt = 1.2 - 0.7j
        err_cp = abs(np.linalg.det(lt * np.eye(3) - St) - (lt * (lt**2 - At * lt + At) + 1j * Bt * np.tanh(np.pi * zv) * (lt - 1.0) * (lt - 2.0)))

        # Top-right 8x8 of J Q_L J vs R_inf = Qtilde_inf^T at L = 320
        EL, _ = pick_far_E(Et, 0.05, 320)
        QL320 = build_Q_L_exact(320, EL)
        J320 = np.eye(320)[::-1]
        Qh_r, Qw_r, _ = build_Q_inf_gl(EL, N=8, n_gl=64, right_action=True)
        R_inf_8 = (Qh_r + Qw_r).T
        err_tr320 = float(np.max(np.abs((J320 @ QL320 @ J320)[:8, :8] - R_inf_8)))

        assert err_rt < 1e-13 and err_liftR < 1e-13 and err_cp < 1e-13 and err_tr320 < 2e-3
        print(f"  {lbl:5s}: |JQJ-Qt^T|={err_rt:.1e}, liftR={err_liftR:.1e}, cp(Sig_t)={err_cp:.1e}, |TR_320-R_inf|={err_tr320:.2e}")

    # General-alpha (alpha = 1.5) adjoint lifting identity (Lemma 6.1(1))
    alpha_t = 1.5
    Aa, A1a, nma = build_A_alpha_and_A1(L_chk, alpha=alpha_t)
    Da = np.diag([1.0] * nma + [np.sqrt(alpha_t)] * L_chk)
    Ea = 0.5 + 0.3j
    Ga = np.linalg.inv(A1a - Ea * I_n)
    G11a, G22a = Ga[:nma, :nma], Ga[nma:, nma:]
    C0a = A1a[nma:, :nma]
    SEa = A1a[nma:, nma:] - Ea * np.eye(L_chk)
    Qa = alpha_t * np.eye(L_chk) - (alpha_t - 1.0) * (SEa @ G22a)
    Psi_a = np.concatenate([-((alpha_t - 1.0) * (G11a.conj().T @ C0a.conj().T @ v_chk)), np.sqrt(alpha_t) * v_chk])
    lhs_a = (Aa - Ea * I_n).conj().T @ Psi_a
    rhs_a = Da @ (A1a - Ea * I_n).conj().T @ np.concatenate([np.zeros(nma), Qa.conj().T @ v_chk])
    err_a = float(np.max(np.abs(lhs_a - rhs_a)))
    assert err_a < 1e-12
    print(f"  General-alpha (alpha={alpha_t}) adjoint lifting err: {err_a:.2e}")

    print(f"\nALL D3 ITEM 2 (v1.1) CHECKS PASSED. ({time.perf_counter() - t0:.2f}s)")


if __name__ == "__main__":
    main()
