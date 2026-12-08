r"""Verification of three new structural theorems for M17 Deliverable 3 (Open Square Sq_L):

  Theorem 1 (Unconditional second-smallest singular value lower bound):
    For every L >= 1, real alpha >= 1, and every E in C,
      sigma_{N_+ - 1}(A(alpha) - E) >= 1 / (L * B(E, alpha)^{L-1} * (|E| + 1 + sqrt(alpha))^{L-1}),
    proved via the exact rank-2 self-commutator [A(alpha)*, A(alpha)] = (alpha-1)(e_{L-1,L-1} - e_{0,0})
    and 2L-step unique-continuation induction from v(0,0) = 0 on slices x + y = s.

  Theorem 2 (Exact adjoint lifting & zero cokernel ker Q_inf(E)^* = {0} on int(D)):
    (a) Exact finite-L adjoint identity:
          (Sq_+^(L) - E)^* [-G_11^* C_0^* w; sqrt(2) w] = D_2 (Sq_-^(L+1) - E)^* [0; Q_L(E)^* w].
    (b) Exact Hilbert-matrix boundary-flux decay sum_{x=0}^R |Phi(x, R)|^2 -> 0 as R -> inf
        for every w in l^2(Z_{>=0}) (tested on slow l^2 \ l^1 decay w(x) = (x+1)^{-0.6}).

  Theorem 3 (Sharp reduction of det Q_L(E) to a SINGLE singular value):
    (a) Exact singular-value comparison (with sqrt(2) cancellation):
          sigma_{L+1-k}(Q_L(E)) >= sigma_{N_+ + 1 - k}(Sq_+^(L) - E) / ||Sq_-^(L+1) - E||_2
        for all k = 1..L.
    (b) Combined with Theorem 1 and the O(log L) singular-value count of Q_L = Q_hp^reg + Q_walls^reg + Q_pole,
          (1/L^2) log|det Q_L(E)| >= -O_E((log L)/L) + (1/L^2) log sigma_min(Sq_+^(L) - E).
"""

import numpy as np
import scipy.linalg as sla


def build_sq_plus_and_A1(L, alpha=2.0):
    """Build A(alpha) and normal A(1) = Sq_-^(L+1) directly on T = {0 <= x <= y <= L-1}
    with interior x < y ordered first (nm sites) and diagonal x == y last (L sites)."""
    int_sites = [(x, y) for x in range(L) for y in range(x + 1, L)]
    diag_sites = [(x, x) for x in range(L)]
    sites = int_sites + diag_sites
    nm = len(int_sites)
    n = len(sites)
    idx = {s: i for i, s in enumerate(sites)}

    # Build A(1) = Sq_-^(L+1) via bijection (x, y) -> (x, y+1) in T^circ_{L+1} = {0 <= x < y <= L}
    A1 = np.zeros((n, n), dtype=np.complex128)
    for (x, y), i in idx.items():
        xp, yp = x, y + 1
        for dx, dy in ((1, 0), (0, 1), (-1, -1)):
            xq, yq = xp + dx, yp + dy
            if 0 <= xq < yq <= L:
                j = idx[(xq, yq - 1)]
                A1[i, j] += 1.0

    # A(alpha) multiplies off-diagonal couplings between int_sites and diag_sites by sqrt(alpha)
    Aa = A1.copy()
    sa = np.sqrt(alpha)
    Aa[:nm, nm:] *= sa
    Aa[nm:, :nm] *= sa
    return Aa, A1, nm, sites, idx


def main():
    print("=" * 76)
    print("M17 Deliverable 3 - Verification of New Structural Theorems 1, 2, 3")
    print("=" * 76)

    # ------------------------------------------------------------------
    # Theorem 1: Exact induction & sigma_{N_+ - 1}(A(alpha) - E) bound
    # ------------------------------------------------------------------
    print("\n[1] Theorem 1: Exact Self-Commutator + 2L-Step Unique Continuation Bound")
    for L in (6, 10, 16, 22):
        for alpha in (1.5, 2.0):
            Aa, _, nm, sites, idx = build_sq_plus_and_A1(L, alpha=alpha)
            n = Aa.shape[0]
            # Verify exact rank-2 self-commutator [Aa*, Aa] = (alpha - 1)(e_{L-1,L-1} - e_{0,0})
            comm = Aa.conj().T @ Aa - Aa @ Aa.conj().T
            exp_comm = np.zeros_like(comm)
            exp_comm[idx[(0, 0)], idx[(0, 0)]] = -(alpha - 1.0)
            exp_comm[idx[(L - 1, L - 1)], idx[(L - 1, L - 1)]] = +(alpha - 1.0)
            assert np.max(np.abs(comm - exp_comm)) < 1e-13

            # Verify exact induction step on a random vector v with v(0, 0) = 0
            rng = np.random.default_rng(100 * L + int(10 * alpha))
            E = 0.5 + 0.3j
            v = rng.normal(size=n) + 1j * rng.normal(size=n)
            v[idx[(0, 0)]] = 0.0
            v /= np.linalg.norm(v)
            w = (Aa - E * np.eye(n)) @ v
            ws = (Aa.conj().T - np.conj(E) * np.eye(n)) @ v
            # Check ||ws||^2 + (alpha-1)|v(L-1,L-1)|^2 == ||w||^2 + (alpha-1)|v(0,0)|^2
            id_err = abs(
                (np.linalg.norm(ws) ** 2 + (alpha - 1.0) * abs(v[idx[(L - 1, L - 1)]]) ** 2)
                - (np.linalg.norm(w) ** 2 + (alpha - 1.0) * abs(v[idx[(0, 0)]]) ** 2)
            )
            assert id_err < 1e-13
            # Check slice recurrence directly at EVERY site (x, y) != (0, 0)!
            sa = np.sqrt(alpha)
            max_step1_err = 0.0
            max_step2_err = 0.0
            for (x, y), i in idx.items():
                s = x + y
                if s == 0:
                    continue
                if x >= 1:
                    # From (Aa^* - Ebar) v = ws at site (x-1, y-1):
                    # v(x, y) = Ebar v(x-1,y-1) + ws(x-1,y-1) - sum of hops from (x-1,y-1) to lower-sum sites
                    i_prev = idx[(x - 1, y - 1)]
                    rhs = np.conj(E) * v[i_prev] + ws[i_prev]
                    # Subtract all OTHER nonzero entries in row i_prev of Aa^* and check off-diag l1 norm <= 1 + sqrt(alpha)
                    off_l1 = 0.0
                    for j_col in range(n):
                        if j_col != i and abs(Aa[j_col, i_prev]) > 0:
                            xj, yj = sites[j_col]
                            assert xj + yj < s, f"Unexpected non-lower neighbor {(xj,yj)} for {(x,y)}"
                            off_l1 += abs(Aa[j_col, i_prev])
                            rhs -= np.conj(Aa[j_col, i_prev]) * v[j_col]
                    assert off_l1 <= 1.0 + sa + 1e-13, f"Off-diag l1 norm {off_l1} > 1 + sqrt(alpha) at {(x,y)}"
                    max_step1_err = max(max_step1_err, abs(v[i] - rhs))
                else:
                    # x == 0, 1 <= y <= L-1: from (Aa - E) v = w at site (0, y-1)
                    i_prev = idx[(0, y - 1)]
                    coeff = Aa[i_prev, i]  # sqrt(alpha) if y == 1, else 1.0
                    assert abs(coeff - (sa if y == 1 else 1.0)) < 1e-14
                    rhs = E * v[i_prev] + w[i_prev]
                    for j_col in range(n):
                        if j_col != i and abs(Aa[i_prev, j_col]) > 0:
                            xj, yj = sites[j_col]
                            # Only allowed neighbor at same slice s is (1, y-1) (already covered by Step 1!)
                            assert xj + yj <= s and (xj + yj < s or (xj == 1 and yj == y - 1))
                            rhs -= Aa[i_prev, j_col] * v[j_col]
                    max_step2_err = max(max_step2_err, abs(v[i] - rhs / coeff))
            assert max_step1_err < 1e-13 and max_step2_err < 1e-13

            # Compute actual sigma_{n-1}(Aa - E) vs Theorem 1 analytic lower bound
            sv = sla.svdvals(Aa - E * np.eye(n))
            B_E = (1.0 + sa) * abs(E) + sa * (1.0 + sa) + 1.0
            D_E = abs(E) + 1.0 + sa
            log_lb = -np.log(L) - (L - 1) * np.log(B_E) - (L - 1) * np.log(D_E)
            assert np.log(sv[-2]) >= log_lb
            print(
                f"  L={L:2d}, a={alpha:.1f}: id_err={id_err:.1e}, rec_err=({max_step1_err:.1e},{max_step2_err:.1e}), "
                f"s_{{n-1}}={sv[-2]:.4f}, s_n={sv[-1]:.4f}, log(s_{{n-1}})/L={np.log(sv[-2])/L:+.3f} >= {log_lb/L:+.3f}"
            )

    # ------------------------------------------------------------------
    # Theorem 2a & 3a: Exact adjoint lifting & factor-of-1 SV comparison
    # ------------------------------------------------------------------
    print("\n[2] Theorems 2a & 3a: Exact Adjoint Lifting & Factor-of-1 SV Comparison for Q_L(E)")
    for L in (10, 18, 26):
        Ap, A1, nm, sites, idx = build_sq_plus_and_A1(L, alpha=2.0)
        n = Ap.shape[0]
        I_n = np.eye(n, dtype=np.complex128)
        D2 = np.diag([1.0] * nm + [np.sqrt(2.0)] * L)
        D2_inv = np.diag([1.0] * nm + [1.0 / np.sqrt(2.0)] * L)
        for E in (0.07 + 0.04j, 0.5 + 0.3j, 2.3 + 0.05j):
            G = np.linalg.inv(A1 - E * I_n)
            G11 = G[:nm, :nm]
            G22 = G[nm:, nm:]
            C0 = A1[nm:, :nm]
            Add = A1[nm:, nm:]
            Q = 2.0 * np.eye(L) - (Add - E * np.eye(L)) @ G22

            # Verify exact adjoint lifting identity (Theorem 2a) on random w in C^L
            rng = np.random.default_rng(77 * L)
            w = rng.normal(size=L) + 1j * rng.normal(size=L)
            Psi = np.concatenate([-(G11.conj().T @ C0.conj().T @ w), np.sqrt(2.0) * w])
            lhs = (Ap - E * I_n).conj().T @ Psi
            rhs = D2 @ (A1 - E * I_n).conj().T @ np.concatenate([np.zeros(nm), Q.conj().T @ w])
            lift_err = float(np.max(np.abs(lhs - rhs)))
            assert lift_err < 1e-11

            # Verify exact block formula Q^{-1} = P_D (A1 - E) D2 (Ap - E)^{-1} D2^{-1} P_D^*
            Ap_inv = np.linalg.inv(Ap - E * I_n)
            Q_inv_exact = np.linalg.inv(Q)
            Q_inv_block = ((A1 - E * I_n) @ D2 @ Ap_inv @ D2_inv)[nm:, nm:]
            blk_err = float(np.max(np.abs(Q_inv_exact - Q_inv_block)))
            assert blk_err < 1e-11

            # Verify exact factor-of-1 singular value inequality (Theorem 3a) for ALL k = 1..L!
            sv_Q = sla.svdvals(Q)          # descending length L
            sv_Ap = sla.svdvals(Ap - E * I_n)  # descending length n
            norm_A1E = float(sla.svdvals(A1 - E * I_n)[0])
            ratios = []
            for k in range(1, L + 1):
                lhs_sv = sv_Q[L - k]
                rhs_sv = sv_Ap[n - k] / norm_A1E
                assert lhs_sv >= rhs_sv - 1e-12, f"SV inequality failed at k={k}: {lhs_sv} < {rhs_sv}"
                ratios.append(lhs_sv / rhs_sv)
            print(
                f"  L={L:2d}, E={str(E):>12s}: lift_err={lift_err:.1e}, Qinv_blk_err={blk_err:.1e}, "
                f"min_k(sv_Q / (sv_Ap/||A1-E||))={min(ratios):.4f} >= 1.0, smin(Q)={sv_Q[-1]:.4f}"
            )

    # ------------------------------------------------------------------
    # Theorem 2b: Hilbert-matrix boundary-flux decay ||Phi(., R)||_2^2 -> 0
    #             for a slow-decaying w in l^2 \ l^1 (w(x') = (x'+1)^{-0.6})
    # ------------------------------------------------------------------
    print("\n[3] Theorem 2b: Infinite-Wedge Boundary Flux sum_{x=0}^R |Phi(x,R)|^2 -> 0 (w in l^2 \\ l^1)")
    E = 0.5 + 0.3j
    Nfft = 1024
    k2 = np.arange(Nfft)[:, None]
    k3 = np.arange(Nfft)[None, :]
    # Build G_inf(a, b; E) on [-Nfft/2, Nfft/2)^2 via 2x2 shifted FFT
    G_grid = np.zeros((Nfft, Nfft), dtype=np.complex128)
    # Precompute 4 shifted FFT tables
    shifted_ffts = []
    for s2 in (0.25, 0.75):
        for s3 in (0.25, 0.75):
            q2 = 2.0 * np.pi * (k2 + s2) / Nfft
            q3 = 2.0 * np.pi * (k3 + s3) / Nfft
            q1 = -(q2 + q3)
            denom = np.exp(1j * q1) + np.exp(1j * q2) + np.exp(1j * q3) - E
            inv_d = np.where(np.abs(denom) > 0.2 / Nfft, 1.0 / denom, 0.0)
            shifted_ffts.append((s2, s3, np.fft.ifft2(inv_d)))

    def eval_G_inf(a, b):
        out = np.zeros(np.broadcast_shapes(a.shape, b.shape), dtype=np.complex128)
        for s2, s3, ft in shifted_ffts:
            phase = np.exp(1j * 2.0 * np.pi * (s2 * a + s3 * b) / Nfft)
            out += 0.25 * ft[a % Nfft, b % Nfft] * phase
        return out

    # Slow l^2 \ l^1 vector w(x') = (x' + 1)^{-0.6} on x' = 0..255
    M_w = 256
    xps = np.arange(M_w)[None, :]
    w_slow = (np.arange(M_w) + 1.0) ** (-0.6)
    w_slow = w_slow / np.linalg.norm(w_slow)
    # Test boundary flux on row y = R for R = 16, 32, 64, 128, 200 (all 6 S_3 terms combined!)
    fluxes = []
    for R in (16, 32, 64, 128, 200):
        xs = np.arange(R + 1)[:, None]
        # s = (0, x+1, R+1), s' = (0, xp+1, xp+2) -> 6 S_3 reflections
        perms = [
            (+1, (0, xps + 1, xps + 2)),
            (-1, (0, xps + 2, xps + 1)),
            (-1, (xps + 1, 0, xps + 2)),
            (-1, (xps + 2, xps + 1, 0)),
            (+1, (xps + 2, 0, xps + 1)),
            (+1, (xps + 1, xps + 2, 0)),
        ]
        K_mat = np.zeros((R + 1, M_w), dtype=np.complex128)
        for sgn, (z1, z2, z3) in perms:
            a = (xs + 1 - z2) - (0 - z1)
            b = (R + 1 - z3) - (0 - z1)
            K_mat += sgn * eval_G_inf(a, b)
        phi_row = K_mat.conj() @ w_slow
        flux = float(np.sum(np.abs(phi_row) ** 2))
        fluxes.append(flux)
        print(f"  R={R:3d}: ||Phi(., R)||_2^2 = {flux:.6e}")
    assert fluxes[-1] < 0.2 * fluxes[0]

    print("\nALL D3 STRUCTURAL CHECKS PASSED.")


if __name__ == "__main__":
    main()
