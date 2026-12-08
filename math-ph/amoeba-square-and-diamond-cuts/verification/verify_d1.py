"""
Verification script for M17 Deliverable 1 v1.2 (Exact Diamond Theorem & Upper Bound).

Verifies firsthand (with active assertions on every claim and key proof step):
  1. Prop 2.1 diagonal similarity sign D_mu^{-1} (T - E I) D_mu = T(F_mu - E) with
     D_mu = diag(e^{-mu.x}), Lemma 3.2 exact unitary block diagonalization on V_R,
     and exact entrywise identity between Jiang-Lee Type II (Eq. S35, alpha=2,beta=1,a=b=1)
     even checkerboard coset on a (2R+1)x(2R+1) square and T_{V_R}(f).
  2. Lemma 3.3(1),(3): exact 3-term cofactor recurrence D_n = -E D_{n-1} + c^2 t D_{n-3},
     denominator-free Binet identity, and uniform remainder bound asserted at EVERY (c, n).
  3. Lemma 3.3(2): direct algebraic check of the (<=) cubic factorization with
     a = sqrt(r/3) e^{-2 pi i m / 3} for m = 0, 1, 2, plus exact tripod locus S_t test.
  4. Lemma 3.1 & Thm 3.4(4): independent 2D grid + continuous minimization of R_E(mu1, mu2)
     confirming argmin = mu* = ((1/3)log|t|, (1/3)log|t|), cross-checked against brute-force
     2D torus quadrature, plus exact closed-form gap formula and interior/exterior iff.
  5. Thm 3.4(2): non-tautological XXH Eqs. (20)-(23) rhombus potentials computed directly
     from the beta1'/beta2' symbol roots (cross-checked against 1D Toeplitz matrices),
     with asserted strict minimality over mu1 and mu2 and evenness in mu2.
  6. Thm 3.4(1): direct real N_R x N_R lattice-matrix log-determinant via 40-digit exact
     sparse mpmath LU (unscaled, R = 10, 15, 20) and float64 splu (t = 1, R = 10..40,
     N <= 3281) asserted against the 60-digit recurrence, unasserted labelled float64 splu
     rounding-drift record at t = 2.5 (R = 10..40), plus asserted O(1/R) convergence
     of Phi_{V_R} -> Phi_diamond through R = 160 (N = 51,521).
"""

import numpy as np
import scipy.integrate as integrate
import scipy.optimize as optimize
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import mpmath as mp


def diamond_pts(R):
    return [(x, y) for x in range(-R, R + 1) for y in range(-R, R + 1) if abs(x) + abs(y) <= R]


def build_diamond_matrix(R, t, E, mu=(0.0, 0.0)):
    """Build dense N_R x N_R matrix T_{V_R}(f_mu) - E I directly from symbol f_mu(z) = f(e^mu z)."""
    pts = diamond_pts(R)
    idx = {p: i for i, p in enumerate(pts)}
    N = len(pts)
    M = np.zeros((N, N), dtype=np.complex128)
    for (x, y), i in idx.items():
        M[i, i] = -E
        for (dx, dy), amp in [((1, 0), 1.0), ((0, 1), 1.0), ((-1, -1), t)]:
            j = idx.get((x - dx, y - dy))
            if j is not None:
                M[i, j] += amp * np.exp(mu[0] * dx + mu[1] * dy)
    return M, pts


def build_diamond_sparse(R, t, E):
    """Build sparse CSC N_R x N_R matrix T_{V_R}(f) - E I directly from lattice definition."""
    pts = diamond_pts(R)
    idx = {p: i for i, p in enumerate(pts)}
    N = len(pts)
    rows, cols, data = [], [], []
    for (x, y), i in idx.items():
        rows.append(i)
        cols.append(i)
        data.append(-E)
        for (dx, dy), amp in [((1, 0), 1.0), ((0, 1), 1.0), ((-1, -1), t)]:
            j = idx.get((x - dx, y - dy))
            if j is not None:
                rows.append(i)
                cols.append(j)
                data.append(amp)
    return sp.csc_matrix((data, (rows, cols)), shape=(N, N), dtype=np.complex128), N


def real_matrix_mp_logdet(R, t, E, dps=40):
    """Exact high-precision log|det(T_{V_R}(f) - E I)| / N_R via sparse partial-pivot LU
    directly on the raw lattice matrix (no sine basis, no recurrence, no rescaling)."""
    mp.mp.dps = dps
    # Order sites by u = x + y then v = x - y so the lattice matrix is tightly banded.
    pts = sorted(diamond_pts(R), key=lambda p: (p[0] + p[1], p[0] - p[1]))
    idx = {p: i for i, p in enumerate(pts)}
    N = len(pts)
    tm, Em = mp.mpc(t), mp.mpc(E)
    rows = []
    for i, (x, y) in enumerate(pts):
        row = {i: -Em}
        for (dx, dy), amp in [((1, 0), mp.mpc(1)), ((0, 1), mp.mpc(1)), ((-1, -1), tm)]:
            j = idx.get((x - dx, y - dy))
            if j is not None:
                row[j] = row.get(j, mp.mpc(0)) + amp
        rows.append(row)
    col_rows = [set() for _ in range(N)]
    for i, row in enumerate(rows):
        for j in row:
            col_rows[j].add(i)
    logdet = mp.mpf(0)
    used = [False] * N
    for k in range(N):
        best_r = None
        best_val = mp.mpf(-1)
        for r in col_rows[k]:
            if not used[r]:
                v = abs(rows[r][k])
                if v > best_val:
                    best_val = v
                    best_r = r
        used[best_r] = True
        piv = rows[best_r][k]
        logdet += mp.log(abs(piv))
        piv_row = rows[best_r]
        del piv_row[k]
        col_rows[k].discard(best_r)
        for r in list(col_rows[k]):
            if used[r]:
                continue
            fac = rows[r].pop(k) / piv
            col_rows[k].discard(r)
            rr = rows[r]
            for j, val in piv_row.items():
                nv = rr.get(j, mp.mpc(0)) - fac * val
                if nv == 0:
                    if j in rr:
                        del rr[j]
                        col_rows[j].discard(r)
                else:
                    rr[j] = nv
                    col_rows[j].add(r)
    return logdet / N


def build_unitary_sine_basis(R, pts):
    """Exact orthonormal basis phi_{j,u} (j=1..R, u=-R..R) and phi_{R+1,u} (u=-R..R, u=R mod 2)."""
    N = len(pts)
    idx = {p: i for i, p in enumerate(pts)}
    cols = []
    for j in range(1, R + 1):
        kj = np.pi * j / (2 * R + 2)
        for u in range(-R, R + 1):
            vec = np.zeros(N, dtype=np.complex128)
            for v in range(-R, R + 1):
                if (u - v) % 2 == 0:
                    x = (u + v) // 2
                    y = (u - v) // 2
                    vec[idx[(x, y)]] = np.sqrt(2.0 / (R + 1)) * np.sin(kj * (v + R + 1))
            cols.append(vec)
    for u in range(-R, R + 1, 2):
        vec = np.zeros(N, dtype=np.complex128)
        for v in range(-R, R + 1, 2):
            x = (u + v) // 2
            y = (u - v) // 2
            vec[idx[(x, y)]] = (1.0 / np.sqrt(R + 1)) * np.sin(0.5 * np.pi * (v + R + 1))
        cols.append(vec)
    return np.column_stack(cols)


def build_block_diagonal(R, t, E):
    blocks = []
    n = 2 * R + 1
    for j in range(1, R + 1):
        cj = 2.0 * np.cos(np.pi * j / (2 * R + 2))
        B = np.diag([-E] * n) + np.diag([cj] * (n - 1), -1) + np.diag([t] * (n - 2), 2)
        blocks.append(B)
    m = R + 1
    B_pi2 = np.diag([-E] * m) + np.diag([t] * (m - 1), 1)
    blocks.append(B_pi2)
    N = sum(b.shape[0] for b in blocks)
    BD = np.zeros((N, N), dtype=np.complex128)
    off = 0
    for b in blocks:
        k = b.shape[0]
        BD[off:off + k, off:off + k] = b
        off += k
    return BD


def quad_roots_unit_safe(b, c):
    """Cancellation-free roots of z^2 + b z + c = 0."""
    disc = np.sqrt(b * b - 4.0 * c)
    # Pick sign aligned with b so -b - sign*disc has no catastrophic cancellation
    if b.real * disc.real + b.imag * disc.imag >= 0.0:
        r1 = -0.5 * (b + disc)
    else:
        r1 = -0.5 * (b - disc)
    r2 = c / r1 if abs(r1) > 0.0 else 0.0j
    return abs(r1), abs(r2)


def find_kinks(g_func, xs):
    """Locate isolated sign-change points on (0, 2pi) given a sorted scan grid xs."""
    gs = [g_func(x) for x in xs]
    pts = []
    for i in range(len(xs) - 1):
        if gs[i] == 0.0 and 0.0 < xs[i] < 2.0 * np.pi:
            pts.append(float(xs[i]))
        elif gs[i] * gs[i + 1] < 0.0:
            pts.append(float(optimize.brentq(g_func, xs[i], xs[i + 1], xtol=1e-14)))
    return pts


def ronkin_R(t, E, mu1, mu2):
    """Ronkin function R_E(mu1, mu2) for general (mu1, mu2) via exact 1D Jensen in z1
    and adaptive quadrature in theta2 (splitting at exact C^0 root-crossing kinks)."""
    r1 = np.exp(mu1)
    r2 = np.exp(mu2)

    def integrand(th2):
        z2 = r2 * np.exp(1j * th2)
        m1, m2 = quad_roots_unit_safe(z2 - E, t / z2)
        return -mu1 + float(np.log(max(r1, m1)) + np.log(max(r1, m2)))

    def equal_mod_fn(th2):
        # |root1| == |root2| implies (z2 - E)^2 * z2 / t is real in [0, 4]
        z2 = r2 * np.exp(1j * th2)
        return float((((z2 - E) ** 2) * z2 / t).imag)

    def cross_fn(th2):
        z2 = r2 * np.exp(1j * th2)
        m1, m2 = quad_roots_unit_safe(z2 - E, t / z2)
        return (m1 - r1) * (m2 - r1)

    base_xs = list(np.linspace(0.0, 2.0 * np.pi, 129))
    eq_kinks = find_kinks(equal_mod_fn, base_xs)
    # Include eq_kinks and their pairwise midpoints in the scan grid so narrow bumps near r1^2 = |t|/r2 are bracketed
    mids = [0.5 * (eq_kinks[i] + eq_kinks[i + 1]) for i in range(len(eq_kinks) - 1)]
    scan_xs = sorted(set(base_xs + eq_kinks + mids))
    raw_kinks = sorted(eq_kinks + find_kinks(cross_fn, scan_xs))
    kinks = []
    for p in raw_kinks:
        if 1e-9 < p < 2.0 * np.pi - 1e-9 and (not kinks or p - kinks[-1] > 1e-7):
            kinks.append(p)
    val, _ = integrate.quad(integrand, 0.0, 2.0 * np.pi, points=kinks, epsabs=1e-11, epsrel=1e-11, limit=200)
    return float(val / (2.0 * np.pi))


def ronkin_R_bruteforce_2d(t, E, mu1, mu2, n_grid=256):
    """Independent 2D torus trapezoid quadrature for R_E(mu1, mu2) (smooth away from f = E)."""
    th = np.linspace(0.0, 2.0 * np.pi, n_grid, endpoint=False)
    z1 = np.exp(mu1 + 1j * th)[:, None]
    z2 = np.exp(mu2 + 1j * th)[None, :]
    vals = z1 + z2 + t / (z1 * z2) - E
    return float(np.mean(np.log(np.abs(vals))))


def phi_diamond_exact(t, E):
    """(2/pi) int_0^{pi/2} log|lambda_1(2 cos k, E)| dk where lam^3 + E lam^2 - c^2 t = 0."""
    def integrand(k):
        c = 2.0 * np.cos(k)
        lams = np.roots([1.0, E, 0.0, -c * c * t])
        return float(np.log(np.max(np.abs(lams))))

    val, _ = integrate.quad(integrand, 0.0, np.pi / 2.0, epsabs=1e-13, epsrel=1e-13, limit=200)
    return float(2.0 * val / np.pi)


def exact_gap_integral(t, E):
    """Closed-form integral for phi(E) - Phi_diamond(E)."""
    a = abs(t) ** (-1.0 / 3.0)

    def integrand(k):
        c = 2.0 * np.cos(k)
        if c < 1e-15:
            r1 = 0.0
            r2 = r3 = np.sqrt(abs(E / t))
        else:
            roots = np.roots([t, 0.0, -E, c])
            r1, r2, r3 = np.sort(np.abs(roots))
        val = 0.0
        if r1 > a:
            val += np.log(r1 / a)
        if 0.0 < r2 < a:
            val += np.log(a / r2)
        if 0.0 < r3 < a:
            val += np.log(a / r3)
        return float(val)

    val, _ = integrate.quad(integrand, 0.0, np.pi / 2.0, epsabs=1e-12, epsrel=1e-12, limit=200)
    return float(2.0 * val / np.pi)


def det_chain_mp(n, c, t, E):
    """Exact arbitrary-precision determinant via recurrence D_n = -E D_{n-1} + c^2 t D_{n-3}."""
    d0, d1, d2 = mp.mpc(1), -E, E * E
    if n == 0:
        return d0
    if n == 1:
        return d1
    if n == 2:
        return d2
    c2t = c * c * t
    for _ in range(3, n + 1):
        d_new = -E * d2 + c2t * d0
        d0, d1, d2 = d1, d2, d_new
    return d2


def phi_diamond_finite_mp(R, t, E, dps=60):
    mp.mp.dps = dps
    tm, Em = mp.mpc(t), mp.mpc(E)
    n = 2 * R + 1
    N = 2 * R * R + 2 * R + 1
    logdet = (R + 1) * mp.log(abs(Em))
    for j in range(1, R + 1):
        cj = 2 * mp.cos(mp.pi * j / (2 * R + 2))
        dj = det_chain_mp(n, cj, tm, Em)
        logdet += mp.log(abs(dj))
    return logdet / N


def xxh_1d_obc_beta1(b2, t, E):
    """XXH Eq. (20) 1D OBC potential along cut-1 (beta1') directly from the roots of
    H(b1', b2') - E = c b1' + t (b1')^{-2} - E = 0 (p1 = 2, q1 = 1), NOT from the lambda cubic:
    Phi_{1D} = log|f^{(1)}_{q1}| + sum_{n=p1+1}^{p1+q1} log|beta_{1,n}| = log|c| + log|b1'_max|."""
    c = b2 + 1.0 / b2
    if abs(c) < 1e-14:
        return float(np.log(abs(E)))
    # c (b1')^3 - E (b1')^2 + t = 0
    roots = np.roots([c, -E, 0.0, t])
    return float(np.log(abs(c)) + np.log(np.max(np.abs(roots))))


def xxh_1d_obc_beta2(b1, t, E):
    """XXH Eq. (20) 1D OBC potential along cut-2 (beta2') directly from the roots of
    H(b1', b2') - E = b1'(b2' + b2'^{-1}) + t (b1')^{-2} - E = 0 (p2 = 1, q2 = 1):
    Phi_{1D} = log|b1'| + log|b2'_max|."""
    m1, m2 = quad_roots_unit_safe((t / (b1 * b1) - E) / b1, 1.0 + 0.0j)
    return float(np.log(abs(b1)) + np.log(max(m1, m2)))


def xxh_M1(mu1, t, E):
    """XXH Eq. (21): integral over k1 in [0, 2pi) of 1D OBC potential along cut-2."""
    def integrand(k1):
        return xxh_1d_obc_beta2(np.exp(mu1 + 1j * k1), t, E)

    def equal_mod_fn(k1):
        # Reciprocal roots satisfy |r1|=|r2|=1 iff q = (t/b1^2 - E)/b1 is real in [-2, 2]
        b1 = np.exp(mu1 + 1j * k1)
        return float(((t / (b1 * b1) - E) / b1).imag)

    kinks = find_kinks(equal_mod_fn, list(np.linspace(0.0, 2.0 * np.pi, 129)))
    val, _ = integrate.quad(integrand, 0.0, 2.0 * np.pi, points=kinks, epsabs=1e-12, epsrel=1e-12, limit=200)
    return float(val / (2.0 * np.pi))


def xxh_M2(mu2, t, E):
    """XXH Eq. (22): integral over k2 in [0, 2pi) of 1D OBC potential along cut-1."""
    def integrand(k2):
        return xxh_1d_obc_beta1(np.exp(mu2 + 1j * k2), t, E)

    val, _ = integrate.quad(integrand, 0.0, 2.0 * np.pi, epsabs=1e-11, epsrel=1e-11, limit=200)
    return float(val / (2.0 * np.pi))


def main():
    print("=" * 76)
    print("M17 Deliverable 1 v1.2 - Independent Verification Suite")
    print("=" * 76)

    # 1. Prop 2.1 diagonal similarity sign + Lemma 3.2 exact unitary block diagonalization
    print("\n[1] Prop 2.1 Similarity Sign & Lemma 3.2 Unitary Block Diagonalization:")
    mu_test = (0.37, -0.52)
    M_raw, pts5 = build_diamond_matrix(5, 2.5, 0.5 + 0.3j, mu=(0.0, 0.0))
    M_fmu, _ = build_diamond_matrix(5, 2.5, 0.5 + 0.3j, mu=mu_test)
    d_minus = np.array([np.exp(-(mu_test[0] * x + mu_test[1] * y)) for (x, y) in pts5])
    D_minus = np.diag(d_minus)
    D_minus_inv = np.diag(1.0 / d_minus)
    sim_sign_err = np.linalg.norm(D_minus_inv @ M_raw @ D_minus - M_fmu, ord=np.inf)
    wrong_sign_err = np.linalg.norm(D_minus @ M_raw @ D_minus_inv - M_fmu, ord=np.inf)
    print(f"  Prop 2.1 D_mu = diag(e^{{-mu.x}}): ||D^-1 M D - T(f_mu-E)||_inf = {sim_sign_err:.2e} (wrong sign = {wrong_sign_err:.2e})")
    assert sim_sign_err < 1e-13 and wrong_sign_err > 1.0

    for R, t, E in [(5, 1.0, 0.5 + 0.3j), (8, 2.5, 0.5 + 0.3j), (10, -1.2 + 0.7j, 0.4 - 0.6j)]:
        M, pts = build_diamond_matrix(R, t, E)
        U = build_unitary_sine_basis(R, pts)
        BD = build_block_diagonal(R, t, E)
        unit_err = np.linalg.norm(U.conj().T @ U - np.eye(len(pts)), ord=np.inf)
        sim_err = np.linalg.norm(U.conj().T @ M @ U - BD, ord=np.inf)
        print(f"  R={R:2d}, t={str(t):11s}, N={len(pts):3d}: ||U*U-I||_inf={unit_err:.2e}, ||U*MU-BD||_inf={sim_err:.2e}")
        assert unit_err < 1e-13 and sim_err < 1e-13

    # Exact entrywise identity: Jiang-Lee Type II (Eq. S35, alpha=2, beta=1, a=b=1) even checkerboard coset == T_{V_R}(f)
    R_jl, t_jl = 6, 2.5
    L_jl = 2 * R_jl + 1
    idx_sq = {(m, n): k for k, (m, n) in enumerate((m, n) for m in range(L_jl) for n in range(L_jl))}
    H_II = np.zeros((L_jl * L_jl, L_jl * L_jl), dtype=np.complex128)
    for (m, n), k in idx_sq.items():
        for (dm, dn), amp in [((2, 0), t_jl), ((-1, 1), 1.0), ((-1, -1), 1.0)]:
            j = idx_sq.get((m + dm, n + dn))
            if j is not None:
                H_II[k, j] += amp
    c_even = [idx_sq[(m, n)] for m in range(L_jl) for n in range(L_jl) if (m + n) % 2 == 0]
    c_odd = [idx_sq[(m, n)] for m in range(L_jl) for n in range(L_jl) if (m + n) % 2 == 1]
    cross_err = float(max(np.max(np.abs(H_II[np.ix_(c_even, c_odd)])), np.max(np.abs(H_II[np.ix_(c_odd, c_even)]))))
    M_dm6, pts6 = build_diamond_matrix(R_jl, t_jl, 0.0)
    perm_jl = [idx_sq[(x + y + R_jl, x - y + R_jl)] for (x, y) in pts6]
    jl_coset_err = float(np.max(np.abs(H_II[np.ix_(perm_jl, perm_jl)] - M_dm6)))
    print(f"  Jiang-Lee Type II (L={L_jl}, R={R_jl}, t={t_jl}): cross_coset={cross_err:.2e}, ||H_II|_even - T_{{V_R}}(f)||_max={jl_coset_err:.2e}")
    assert cross_err == 0.0 and jl_coset_err == 0.0

    # 2. Lemma 3.3(1),(3): recurrence + Binet + uniform remainder bound asserted at EVERY (c, n)
    print("\n[2] Exact Recurrence & Denominator-Free Binet Bound (t=2.5, E=0.5+0.3j):")
    t, E = 2.5, 0.5 + 0.3j
    checked_pairs = 0
    for c in [0.0, 1e-9, 0.05, 0.8, 1.999, 2.0]:
        max_rel = 0.0
        max_ratio_over_bound = 0.0
        lams = np.roots([1.0, E, 0.0, -c * c * t])
        l1, l2, l3 = lams[np.argsort(np.abs(lams))[::-1]]
        rho = abs(l2) / abs(l1)
        denom = (l1 - l2) * (l1 - l3)
        for n in [1, 2, 3, 7, 15, 25]:
            M_n = np.diag([-E] * n)
            if n >= 2:
                M_n += np.diag([c] * (n - 1), 1)
            if n >= 3:
                M_n += np.diag([t] * (n - 2), -2)
            d_mat = np.linalg.det(M_n)
            d_rec = complex(det_chain_mp(n, mp.mpf(c), mp.mpc(t), mp.mpc(E)))
            t1 = (l1 ** (n + 2)) / denom
            s1 = sum((l2 ** r) * (l3 ** (n - r)) for r in range(n + 1))
            s2 = sum((l2 ** r) * (l3 ** (n + 1 - r)) for r in range(n + 2))
            rem = (l2 * l3 * s1 - l1 * s2) / denom
            d_binet = t1 + rem
            rel_err = abs(d_mat - d_binet) / max(1.0, abs(d_mat))
            rec_err = abs(d_mat - d_rec) / max(1.0, abs(d_mat))
            ratio = abs(rem / t1)
            bound = 2.0 * (n + 2) * (rho ** (n + 1))
            assert rel_err < 1e-11, f"Binet mismatch: c={c}, n={n}, err={rel_err}"
            assert rec_err < 1e-11, f"Recurrence mismatch: c={c}, n={n}, err={rec_err}"
            assert ratio <= bound + 1e-15, f"Bound failed: c={c}, n={n}, ratio={ratio} > {bound}"
            max_rel = max(max_rel, rel_err)
            if bound > 0:
                max_ratio_over_bound = max(max_ratio_over_bound, ratio / bound)
            checked_pairs += 1
        print(f"  c={c:7.4g}: max_rel_err={max_rel:.2e}, rho={rho:.5f}, max(|delta_n|/bound)={max_ratio_over_bound:.4f} <= 1")
    assert checked_pairs == 36

    # 3. Lemma 3.3(2): direct (<=) factorization check + exact tripod locus S_t
    print("\n[3] Lemma 3.3(2) Direct (<=) Factorization & Tripod Locus S_t:")
    max_fac_err = 0.0
    for m in [0, 1, 2]:
        for r in [0.3, 1.5, 3.0]:
            E_tilde = r * np.exp(2j * np.pi * m / 3.0)
            c_val = (2.0 / (3.0 * np.sqrt(3.0))) * (r ** 1.5)
            a_fix = np.sqrt(r / 3.0) * np.exp(-2j * np.pi * m / 3.0)
            poly_fac = np.poly([a_fix, a_fix, -2.0 * a_fix])
            poly_target = np.array([1.0, 0.0, -E_tilde, c_val], dtype=np.complex128)
            fac_err = float(np.max(np.abs(poly_fac - poly_target)))
            max_fac_err = max(max_fac_err, fac_err)
            assert fac_err < 1e-14, f"Factorization failed for m={m}, r={r}: err={fac_err}"
    print(f"  Direct (zeta-a)^2(zeta+2a) == zeta^3 - E~ zeta + c (m=0,1,2; r=0.3,1.5,3): max_err={max_fac_err:.2e}")

    t_cplx = 2.5 * np.exp(0.4j)
    t_cbrt = abs(t_cplx) ** (1.0 / 3.0) * np.exp(1j * np.angle(t_cplx) / 3.0)
    cs = np.linspace(0.0, 2.0, 4001)
    tests_tripod = [
        ("ON S_t (r=1.5, m=0)", 1.5 * t_cbrt, True),
        ("ON S_t (r=2.9, m=1)", 2.9 * t_cbrt * np.exp(2j * np.pi / 3), True),
        ("ON S_t (r=2.1, m=2)", 2.1 * t_cbrt * np.exp(4j * np.pi / 3), True),
        ("OFF S_t (r=3.2, m=0)", 3.2 * t_cbrt, False),
        ("OFF S_t (r=-1.5, m=0)", -1.5 * t_cbrt, False),
        ("OFF S_t (0.5+0.3j)", 0.5 + 0.3j, False),
    ]
    for label, Ev, on_st in tests_tripod:
        max_rho = 0.0
        for c in cs:
            lams = np.roots([1.0, Ev, 0.0, -c * c * t_cplx])
            mags = np.sort(np.abs(lams))[::-1]
            if mags[0] > 0:
                max_rho = max(max_rho, mags[1] / mags[0])
        print(f"  {label:24s}: max_c |lam2/lam1| = {max_rho:.6f} (expected {'= 1' if on_st else '< 1'})")
        if on_st:
            assert max_rho > 0.999
        else:
            assert max_rho < 0.999

    # 4. Lemma 3.1 independent 2D Ronkin minimization + Thm 3.4(4) closed-form gap
    print("\n[4] Lemma 3.1 2D Ronkin Minimization & Thm 3.4(4) Exact Gap Formula:")
    # Cross-check ronkin_R against brute-force 2D torus average at a smooth exterior point
    r_quad = ronkin_R(2.5, 3.5 + 2.0j, 0.5, -0.2)
    r_2d = ronkin_R_bruteforce_2d(2.5, 3.5 + 2.0j, 0.5, -0.2, n_grid=256)
    print(f"  Ronkin cross-check (quad vs 2D torus at exterior mu=(0.5,-0.2)): diff={abs(r_quad-r_2d):.2e}")
    assert abs(r_quad - r_2d) < 1e-10

    # Independent 2D grid + Powell minimization of R_E(mu1, mu2)
    offsets = [-0.5, -0.2, -0.05, 0.0, 0.05, 0.2, 0.5]
    for label, tv, Ev, is_interior in [
        ("t=1.0, int", 1.0, 0.5 + 0.3j, True),
        ("t=2.5e^{0.4i}, int", 2.5 * np.exp(0.4j), 0.5 + 0.3j, True),
        ("t=2.5, ext", 2.5, 3.5 + 2.0j, False),
    ]:
        ms = np.log(abs(tv)) / 3.0
        val_star = ronkin_R(tv, Ev, ms, ms)
        min_excess_nonzero = float("inf")
        for d1 in offsets:
            for d2 in offsets:
                v = ronkin_R(tv, Ev, ms + d1, ms + d2)
                if d1 == 0.0 and d2 == 0.0:
                    continue
                min_excess_nonzero = min(min_excess_nonzero, v - val_star)
        if is_interior:
            assert min_excess_nonzero > 1e-4, f"mu* not strict grid min for {label}: {min_excess_nonzero}"
            res = optimize.minimize(
                lambda m: ronkin_R(tv, Ev, m[0], m[1]),
                x0=np.array([ms + 0.6, ms - 0.5]),
                method="Nelder-Mead",
                options={"xatol": 1e-6, "fatol": 1e-10, "maxiter": 400},
            )
            dist = float(np.linalg.norm(res.x - np.array([ms, ms])))
            print(f"  2D min ({label:18s}): mu*={ms:.5f}, opt_mu=({res.x[0]:.5f},{res.x[1]:.5f}), |mu_opt-mu*|={dist:.2e}, min_grid_excess={min_excess_nonzero:.2e}")
            assert dist < 1e-4 and abs(res.fun - val_star) < 1e-9
        else:
            # Exterior: R_E is constant on the central amoeba-complement hole containing mu*,
            # and strictly larger outside it (at |d| = 0.5, wait—verify non-negativity everywhere).
            assert min_excess_nonzero >= -1e-11, f"mu* violated on exterior {label}: {min_excess_nonzero}"
            far_excess = ronkin_R(tv, Ev, ms + 2.0, ms - 2.0) - val_star
            assert far_excess > 0.5
            print(f"  2D min ({label:18s}): mu*={ms:.5f}, min_grid_excess={min_excess_nonzero:.2e} (>=0), far_excess={far_excess:.4f}")

    # Gap formula across interior / exterior / cusp-neighborhood points
    for t_val, E_val, where in [
        (1.0, 0.5 + 0.3j, "interior"),
        (2.5, 0.5 + 0.3j, "interior"),
        (1.0, 1.8 + 0.15j, "interior near cusp"),
        (1.0, 1.8 + 0.4j, "exterior near cusp"),
        (1.0, -0.8 + 0.0j, "interior (neg real)"),
        (1.0, 2.0 + 1.5j, "exterior"),
        (1.0, -1.2 + 0.0j, "exterior (neg real, |-1.2|>1)"),
        (2.5, 3.5 + 2.0j, "exterior"),
    ]:
        ms = np.log(abs(t_val)) / 3.0
        phi_am = ronkin_R(t_val, E_val, ms, ms)
        phi_dm = phi_diamond_exact(t_val, E_val)
        gap_direct = phi_am - phi_dm
        gap_formula = exact_gap_integral(t_val, E_val)
        print(f"  t={t_val:3.1f}, E={str(E_val):12s} ({where:29s}): phi={phi_am:.9f}, Phi_dm={phi_dm:.9f}, gap={gap_direct:.9f}, diff={abs(gap_direct-gap_formula):.2e}")
        assert abs(gap_direct - gap_formula) < 1e-9
        if where.startswith("interior"):
            assert gap_direct > 1e-5
        else:
            assert abs(gap_direct) < 1e-9

    # 5. Non-tautological XXH Eqs. (20)-(23) check (independent beta1'/beta2' root formula + 1D matrix check + asserted minimality)
    print("\n[5] Non-Tautological XXH Eqs. (20)-(23) Rhombus Potentials & Asserted Minimality:")
    # First check XXH Eq. (20) 1D OBC root formula directly against explicit 1D Toeplitz matrices (no recurrence)
    t5, E5 = 2.5, 0.5 + 0.3j
    b2_sample = np.exp(0.15 + 0.7j)
    c_sample = b2_sample + 1.0 / b2_sample
    # Direct banded LU on explicit 1D Toeplitz matrix T_n(c b1' + t (b1')^{-2} - E) at n = 350, 349
    def banded_1d_logdet_mp(n, c_val, t_val, E_val, dps=50):
        mp.mp.dps = dps
        cm, tm, Em = mp.mpc(c_val), mp.mpc(t_val), mp.mpc(E_val)
        rows = []
        for i in range(n):
            r = {i: -Em}
            if i + 1 < n:
                r[i + 1] = cm
            if i - 2 >= 0:
                r[i - 2] = tm
            rows.append(r)
        logd = mp.mpf(0)
        for k in range(n):
            piv_i = max(range(k, min(n, k + 3)), key=lambda i: abs(rows[i].get(k, 0)))
            if piv_i != k:
                rows[k], rows[piv_i] = rows[piv_i], rows[k]
            piv = rows[k][k]
            logd += mp.log(abs(piv))
            for i in range(k + 1, min(n, k + 3)):
                if k in rows[i]:
                    fac = rows[i].pop(k) / piv
                    for j, v in rows[k].items():
                        if j > k:
                            rows[i][j] = rows[i].get(j, mp.mpc(0)) - fac * v
        return logd

    phi1d_mat_cut1 = float(banded_1d_logdet_mp(350, c_sample, t5, E5) - banded_1d_logdet_mp(349, c_sample, t5, E5))
    phi1d_xxh_cut1 = xxh_1d_obc_beta1(b2_sample, t5, E5)
    assert abs(phi1d_mat_cut1 - phi1d_xxh_cut1) < 1e-12
    # 1D Toeplitz along cut-2 has tridiagonal symbol b1'(b2' + b2'^{-1}) + (t b1'^{-2} - E)
    b1_sample = np.exp(0.2 + 0.5j)
    diag2 = t5 / (b1_sample * b1_sample) - E5
    T2_80 = np.diag([diag2] * 80) + np.diag([b1_sample] * 79, 1) + np.diag([b1_sample] * 79, -1)
    T2_79 = T2_80[:79, :79]
    _, ld80 = np.linalg.slogdet(T2_80)
    _, ld79 = np.linalg.slogdet(T2_79)
    phi1d_mat_cut2 = float(ld80 - ld79)
    phi1d_xxh_cut2 = xxh_1d_obc_beta2(b1_sample, t5, E5)
    assert abs(phi1d_mat_cut2 - phi1d_xxh_cut2) < 1e-10
    print(f"  XXH Eq. (20) vs explicit 1D Toeplitz matrices: cut-1 err={abs(phi1d_mat_cut1-phi1d_xxh_cut1):.2e}, cut-2 err={abs(phi1d_mat_cut2-phi1d_xxh_cut2):.2e}")

    mu_star_25 = float(np.log(2.5) / 3.0)
    m1_grid = [mu_star_25 + d for d in [-0.4, -0.2, -0.05, 0.0, 0.05, 0.2, 0.4]]
    m1_vals = [(m, xxh_M1(m, t5, E5)) for m in m1_grid]
    m1_star = m1_vals[3][1]
    for idx_m, (m, v) in enumerate(m1_vals):
        if idx_m != 3:
            assert v > m1_star + 1e-5, f"M1 not strictly minimal at mu*: mu1={m}, v={v}, v*={m1_star}"

    m2_grid = [-0.5, -0.2, -0.05, 0.0, 0.05, 0.2, 0.5]
    m2_vals = [(m, xxh_M2(m, t5, E5)) for m in m2_grid]
    m2_zero = m2_vals[3][1]
    for idx_m, (m, v) in enumerate(m2_vals):
        if idx_m != 3:
            assert v > m2_zero + 1e-5, f"M2 not strictly minimal at 0: mu2={m}, v={v}, v0={m2_zero}"
    # Assert evenness M2(-mu2) == M2(mu2)
    for k_sym in range(3):
        assert abs(m2_vals[k_sym][1] - m2_vals[6 - k_sym][1]) < 1e-11

    phi_am_25 = ronkin_R(t5, E5, mu_star_25, mu_star_25)
    phi_dm_25 = phi_diamond_exact(t5, E5)
    assert abs(m1_star - phi_am_25) < 1e-9
    assert abs(m2_zero - phi_dm_25) < 1e-9
    assert m2_zero < m1_star - 0.1
    print(f"  XXH Eq. (21) M1(mu*={mu_star_25:.5f}) = {m1_star:.9f} (matches phi = {phi_am_25:.9f}, strict min on grid)")
    print(f"  XXH Eq. (22) M2(0.00000)         = {m2_zero:.9f} (matches Phi_dm = {phi_dm_25:.9f}, even & strict min on grid)")
    print(f"  XXH Eq. (23) min(Phi~1, Phi~2)   = {min(m1_star, m2_zero):.9f} == Phi_diamond")

    # 6. Direct real lattice-matrix log-det vs 60-digit recurrence & asserted O(1/R) convergence
    print("\n[6] Real Lattice-Matrix Log-Det vs. 60-Digit Recurrence & O(1/R) Convergence:")
    # 6a. Exact 40-digit sparse mpmath LU on the RAW unscaled lattice matrix (no sine basis, no recurrence)
    for tv, Ev in [(2.5, 0.5 + 0.3j), (-1.2 + 0.7j, 0.4 - 0.6j)]:
        for R in [10, 15, 20]:
            p_real = real_matrix_mp_logdet(R, tv, Ev, dps=40)
            p_rec = phi_diamond_finite_mp(R, tv, Ev, dps=60)
            diff = float(abs(p_real - p_rec))
            N = 2 * R * R + 2 * R + 1
            print(f"  RAW lattice mp-LU (dps=40) t={str(tv):10s} R={R:2d} (N={N:3d}): Phi_mat={float(p_real):.12f}, diff_vs_rec={diff:.2e}")
            assert diff < 1e-34, f"Real matrix LU != recurrence: diff={diff}"

    # 6b. Real sparse float64 splu on t = 1.0 up to R = 40 (N = 3,281)
    for R in [10, 20, 30, 40]:
        A_sp, N = build_diamond_sparse(R, 1.0, 0.5 + 0.3j)
        lu = spla.splu(A_sp)
        p_lu = float((np.sum(np.log(np.abs(lu.U.diagonal()))) + np.sum(np.log(np.abs(lu.L.diagonal())))) / N)
        p_rec = float(phi_diamond_finite_mp(R, 1.0, 0.5 + 0.3j, dps=60))
        diff = abs(p_lu - p_rec)
        print(f"  RAW lattice splu  (f64)    t=1.0        R={R:2d} (N={N:4d}): Phi_mat={p_lu:.12f}, diff_vs_rec={diff:.2e}")
        assert diff < 1e-8, f"splu mismatch at R={R}: diff={diff}"

    # 6b-note. Unasserted labelled diagnostic record of float64 splu rounding drift at t = 2.5
    # (SuperLU/BLAS rounding-dependent; intentionally unasserted)
    phi_dm_25_ref = phi_diamond_exact(2.5, 0.5 + 0.3j)
    phi_am_25_ref = ronkin_R(2.5, 0.5 + 0.3j, np.log(2.5) / 3.0, np.log(2.5) / 3.0)
    print(f"  [RECORD ONLY - unasserted f64 splu drift, t=2.5, E=0.5+0.3j, Phi_dm={phi_dm_25_ref:.6f}, phi={phi_am_25_ref:.6f}]:")
    for R in [10, 20, 30, 40]:
        A_sp, N = build_diamond_sparse(R, 2.5, 0.5 + 0.3j)
        lu = spla.splu(A_sp)
        p_lu = float((np.sum(np.log(np.abs(lu.U.diagonal()))) + np.sum(np.log(np.abs(lu.L.diagonal())))) / N)
        p_rec = float(phi_diamond_finite_mp(R, 2.5, 0.5 + 0.3j, dps=60))
        print(f"    t=2.5 R={R:2d} (N={N:4d}): Phi_splu={p_lu:.9f}, Phi_rec={p_rec:.9f}, splu-rec={p_lu - p_rec:+.3e}")

    # 6c. 60-digit O(1/R) convergence table with assertions
    for t_val in [1.0, 2.5]:
        E_val = 0.5 + 0.3j
        lim = phi_diamond_exact(t_val, E_val)
        print(f"  60-digit convergence t = {t_val}, E = {E_val}, Phi_diamond = {lim:.9f}:")
        prev_gap = float("inf")
        scaled_vals = []
        for R in [10, 20, 40, 80, 160]:
            val = float(phi_diamond_finite_mp(R, t_val, E_val, dps=60))
            gap = lim - val
            scaled = R * gap
            print(f"    R={R:3d} (N={2*R*R+2*R+1:5d}): Phi_R={val:.9f}, lim-Phi_R={gap:.6e}, R*(lim-Phi_R)={scaled:.5f}")
            assert 0.0 < gap < prev_gap, f"Non-monotone convergence at t={t_val}, R={R}"
            assert 0.1 < scaled < 1.0, f"O(1/R) scaling out of range at t={t_val}, R={R}: {scaled}"
            prev_gap = gap
            scaled_vals.append(scaled)
        # Asymptotic constant stabilizes as R -> inf
        assert abs(scaled_vals[-1] - scaled_vals[-2]) < 0.002

    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
