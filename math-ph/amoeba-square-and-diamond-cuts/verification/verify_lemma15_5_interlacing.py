r"""Standalone verifier for Lemma 15.5 (quantitative Cauchy-interlacing upper
bounds and exterior |E| = 4 walk-count moment bound) in the unified M17 paper.

Verifies directly against explicit finite matrices (zero shortcuts):
  [1] Lemma 15.5(1) — V_+^{per} on Z_{L+4}^2:
      - Commutation [M_{H_E}^{per}, R] = 0 for H_E = |g - E|^2;
      - Exact spectrum of M_{H_E}^{per}|_{V_+^{per}} == {|g(e^{iq_1}, e^{iq_2}) - E|^2}
        over unordered pairs {q_1, q_2} in (2*pi/(L+4)) Z_{L+4};
      - Exact principal-submatrix identity: V_+^{(L)} block of M_{H_E}^{per}|_{V_+^{per}}
        equals P_{V_+^{(L)}} M_{H_E} P_{V_+^{(L)}}^* (and matches >= (Sq_+^{(L)} - E)^*(Sq_+^{(L)} - E));
      - Exact term-by-term Cauchy interlacing of all N_+ = L(L+1)/2 squared singular values
        of Sq_+^{(L)} - E against the N_+ largest eigenvalues of M_{H_E}^{per}|_{V_+^{per}};
      - Explicit truncated-log upper bound of Lemma 15.5(1) with tau = L^{-1/2}.
      FAILING CONTROLS:
        (C1) Under-padded torus Z_{L+1}^2 (padding 1 < hop range 2): wraparound aliasing
             breaks the principal-submatrix identity by O(1) (>= 1.0);
        (C2) Comparing against the N_+ SMALLEST eigenvalues instead of LARGEST breaks
             interlacing by O(1) (> 1.0).
  [2] Lemma 15.5(2) — Exterior Cauchy-interlacing bound on C \ D:
      - Exact principal-submatrix identity T_{V_L}(H_E) = P_{V_L} M_{H_E}^{per} P_{V_L}^*;
      - Exact term-by-term Cauchy interlacing of all L^2 squared singular values of T_{V_L}(g) - E;
      - Explicit exterior inequality Phi_{V_L}(E) <= (1/L^2) sum_{Gamma_{L+4}} log|g-E| - ((8L+16)/L^2) log(delta_E).
  [3] Lemma 15.5(3) — Exterior |E| = 4 walk-count moment bound:
      - Exact walk-count inequality 0 <= int_{T^2} g^m - (1/L^2) Tr(T_{V_L}(g)^m) <= (4m/L) 3^m
        against exact multinomial moments int g^{3k} = (3k)! / (k!)^3;
      - Exact potential bound |Phi_{V_L}(E) - varphi_g(E)| <= 12/L at |E| = 4
        (varphi_g(E) computed directly via 2D torus quadrature to ~1e-14).
      FAILING CONTROL:
        (C3) Replacing the bound by 0 (assuming no boundary walk loss at m = 3) fails by
             exact 6*(2L-1)/L^2 (O(1/L), > 0.5 at L = 12 for L * diff).

Runs cleanly under: python -I -B -W error verify_lemma15_5_interlacing.py
"""
from __future__ import annotations

import math
import os
import sys
import time
import numpy as np
import scipy.linalg as sla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


# Hop table for g(z1, z2) = z1 + z2 + (z1 z2)^{-1} in the Sq_L = T_{V_L}(g)^T convention:
# (Sq_L psi)(x, y) = psi(x+1, y) + psi(x, y+1) + psi(x-1, y-1).
# Under M_g (Eq. 2.1): (M_g psi)(x, y) = psi(x-1, y) + psi(x, y-1) + psi(x+1, y+1).
# Note |g - E|^2 has the same symbol on T^2 for both g and its transpose g^T = \bar g on T^2;
# we explicitly build H_E = (M_{Sq} - E)^*(M_{Sq} - E) for Sq_L and (M_g - E)^*(M_g - E) for T_{V_L}(g).
HOPS_SQ = ((1, 0), (0, 1), (-1, -1))
HOPS_MG = ((-1, 0), (0, -1), (1, 1))


def symbol_HE_coeffs(E: complex, hops: tuple[tuple[int, int], ...]) -> dict[tuple[int, int], complex]:
    """Exact hop coefficients of H_E = (M - E)^*(M - E) on Z^2:
    ((M - E)^*(M - E) psi)(r) = sum_{d} c_d psi(r + d).
    Since (M - E) psi(r) = sum_a m_a psi(r + a) with m_a = 1 (a in hops), m_0 = -E,
    its adjoint has (M - E)^* phi(r) = sum_a conj(m_a) phi(r - a), so
    c_d = sum_{b - a = d} conj(m_a) m_b."""
    m: dict[tuple[int, int], complex] = {(0, 0): -complex(E)}
    for h in hops:
        m[h] = m.get(h, 0.0j) + 1.0
    coeffs: dict[tuple[int, int], complex] = {}
    for a, ma in m.items():
        for b, mb in m.items():
            d = (b[0] - a[0], b[1] - a[1])
            coeffs[d] = coeffs.get(d, 0.0j) + np.conj(ma) * mb
    return {d: c for d, c in coeffs.items() if abs(c) > 0.0}


def build_periodic_HE(M_size: int, E: complex, hops: tuple[tuple[int, int], ...]) -> np.ndarray:
    """Build exact M_size^2 x M_size^2 periodic convolution matrix M_{H_E}^{per} on Z_{M_size}^2."""
    coeffs = symbol_HE_coeffs(E, hops)
    N = M_size * M_size
    A = np.zeros((N, N), dtype=np.complex128)
    for x in range(M_size):
        for y in range(M_size):
            i = x * M_size + y
            for (dx, dy), c in coeffs.items():
                j = ((x + dx) % M_size) * M_size + ((y + dy) % M_size)
                A[i, j] += c
    return A


def build_open_HE_on_full_square(L: int, E: complex, hops: tuple[tuple[int, int], ...]) -> np.ndarray:
    """Build exact P_{V_L} M_{H_E} P_{V_L}^* (open Z^2 convolution compressed to V_L, NO wrapping)."""
    coeffs = symbol_HE_coeffs(E, hops)
    N = L * L
    A = np.zeros((N, N), dtype=np.complex128)
    for x in range(L):
        for y in range(L):
            i = x * L + y
            for (dx, dy), c in coeffs.items():
                nx, ny = x + dx, y + dy
                if 0 <= nx < L and 0 <= ny < L:
                    A[i, nx * L + ny] += c
    return A


def build_open_truncation(L: int, E: complex, hops: tuple[tuple[int, int], ...]) -> np.ndarray:
    """Build exact L^2 x L^2 open truncation T_{V_L} - E I."""
    N = L * L
    A = -complex(E) * np.eye(N, dtype=np.complex128)
    for x in range(L):
        for y in range(L):
            i = x * L + y
            for dx, dy in hops:
                nx, ny = x + dx, y + dy
                if 0 <= nx < L and 0 <= ny < L:
                    A[i, nx * L + ny] += 1.0
    return A


def build_sym_basis_square(M_size: int) -> tuple[np.ndarray, list[tuple[int, int]]]:
    """Orthonormal basis U_+ of V_+ on {0, ..., M_size - 1}^2 indexed by {(x, y): 0 <= x <= y < M_size}."""
    sites = [(x, y) for x in range(M_size) for y in range(x, M_size)]
    U = np.zeros((M_size * M_size, len(sites)), dtype=np.complex128)
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for col, (x, y) in enumerate(sites):
        if x == y:
            U[x * M_size + y, col] = 1.0
        else:
            U[x * M_size + y, col] = inv_rt2
            U[y * M_size + x, col] = inv_rt2
    return U, sites


def varphi_g_quad(E: complex, n_grid: int = 256) -> float:
    """High-precision 2D torus trapezoidal quadrature of varphi_g(E) for E outside D
    (where log|g(e^{iq}) - E| is smooth and periodic, giving spectral convergence)."""
    qs = 2.0 * np.pi * np.arange(n_grid) / n_grid
    q1, q2 = np.meshgrid(qs, qs, indexing="ij")
    g_vals = np.exp(1j * q1) + np.exp(1j * q2) + np.exp(-1j * (q1 + q2))
    return float(np.mean(np.log(np.abs(g_vals - E))))


def check_part1_symmetric_interlacing() -> None:
    print("\n[1] Lemma 15.5(1): V_+^{per} on Z_{L+4}^2 embedding, exact spectrum, and Cauchy interlacing")
    max_comm_err = 0.0
    max_spec_err = 0.0
    max_submat_err = 0.0
    max_interlace_viol = 0.0
    min_excess_eig = float("inf")

    for L in (6, 10, 14):
        M = L + 4
        U_per, sites_per = build_sym_basis_square(M)
        U_open, sites_open = build_sym_basis_square(L)
        idx_per = {s: i for i, s in enumerate(sites_per)}
        sub_idx = [idx_per[s] for s in sites_open]
        N_plus = len(sites_open)
        assert N_plus == L * (L + 1) // 2
        assert len(sites_per) == M * (M + 1) // 2
        assert len(sites_per) - N_plus == 4 * L + 10

        # Reflection matrix R(x, y) = (y, x) on Z_M^2
        R = np.zeros((M * M, M * M), dtype=np.complex128)
        for x in range(M):
            for y in range(M):
                R[x * M + y, y * M + x] = 1.0

        for E in (0.0 + 0.0j, 0.5 + 0.3j, -0.7 + 0.8j):
            M_per = build_periodic_HE(M, E, HOPS_SQ)
            comm_err = float(np.max(np.abs(M_per @ R - R @ M_per)))
            max_comm_err = max(max_comm_err, comm_err)

            # Restrict M_per to V_+^{per}
            H_per_plus = U_per.conj().T @ M_per @ U_per
            eigs_per_plus = np.sort(sla.eigvalsh(H_per_plus))[::-1]  # descending

            # Analytic spectrum over unordered pairs {q1, q2} in (2*pi/M) Z_M
            qs = 2.0 * np.pi * np.arange(M) / M
            analytic_eigs = []
            for k1 in range(M):
                for k2 in range(k1, M):
                    # Note: for HOPS_SQ, (M_Sq e^{i(q1 x + q2 y)}) = (e^{iq1} + e^{iq2} + e^{-i(q1+q2)}) e^{i q.r}
                    val = np.exp(1j * qs[k1]) + np.exp(1j * qs[k2]) + np.exp(-1j * (qs[k1] + qs[k2])) - E
                    analytic_eigs.append(float(abs(val) ** 2))
            analytic_eigs_arr = np.sort(np.array(analytic_eigs))[::-1]
            spec_err = float(np.max(np.abs(eigs_per_plus - analytic_eigs_arr)))
            max_spec_err = max(max_spec_err, spec_err)

            # Principal submatrix identity: V_+^{(L)} block of H_per_plus == P_{V_+^{(L)}} M_{H_E} P_{V_+^{(L)}}^*
            H_sub_from_per = H_per_plus[np.ix_(sub_idx, sub_idx)]
            H_open_full = build_open_HE_on_full_square(L, E, HOPS_SQ)
            H_open_plus = U_open.conj().T @ H_open_full @ U_open
            submat_err = float(np.max(np.abs(H_sub_from_per - H_open_plus)))
            max_submat_err = max(max_submat_err, submat_err)

            # Operator inequality (Sq_+^{(L)} - E)^*(Sq_+^{(L)} - E) <= P_{V_+^{(L)}} M_{H_E} P_{V_+^{(L)}}^*
            Sq_full = build_open_truncation(L, E, HOPS_SQ)
            Sq_plus = U_open.conj().T @ Sq_full @ U_open
            Gram_plus = Sq_plus.conj().T @ Sq_plus
            excess_eigs = sla.eigvalsh(H_open_plus - Gram_plus)
            min_excess_eig = min(min_excess_eig, float(excess_eigs[0]))

            # Term-by-term Cauchy interlacing: sigma_k(Sq_+ - E)^2 <= eig_k(H_per_plus) for k = 0..N_+-1
            svals_sq = np.sort(sla.eigvalsh(Gram_plus))[::-1]
            viol = float(np.max(svals_sq - eigs_per_plus[:N_plus]))
            max_interlace_viol = max(max_interlace_viol, viol)

            # Explicit truncated-log inequality of Lemma 15.5(1)
            tau = L ** (-0.5)
            lhs_log = float(np.sum(np.log(np.maximum(np.sqrt(np.maximum(svals_sq, 0.0)), 1e-300))))
            h_tau_sum = float(np.sum(np.log(np.maximum(np.sqrt(analytic_eigs_arr), tau))))
            rhs_log = h_tau_sum + (4 * L + 10) * 0.5 * math.log(L)
            assert lhs_log <= rhs_log + 1e-12, f"Truncated log bound failed: {lhs_log} > {rhs_log}"

    print(f"  max ||[M_{{H_E}}^{{per}}, R]||_max             = {max_comm_err:.2e}")
    print(f"  max |spec(M_{{H_E}}^{{per}}|_{{V_+}}) - exact|   = {max_spec_err:.2e}")
    print(f"  max |submatrix(Z_{{L+4}}^2) - P M_{{H_E}} P^*|  = {max_submat_err:.2e}")
    print(f"  min eig(P M_{{H_E}} P^* - (Sq_+-E)^*(Sq_+-E))  = {min_excess_eig:+.2e}")
    print(f"  max term-by-term interlacing violation       = {max_interlace_viol:+.2e}")
    assert max_comm_err < 1e-14
    assert max_spec_err < 1e-13
    assert max_submat_err < 1e-14
    assert min_excess_eig > -1e-13
    assert max_interlace_viol < 1e-13

    # FAILING CONTROL 1: Under-padded torus Z_{L+1}^2 (padding 1 < hop range 2) -> O(1) wraparound aliasing
    L_c, E_c = 10, 0.5 + 0.3j
    U_bad, sites_bad = build_sym_basis_square(L_c + 1)
    U_open, sites_open = build_sym_basis_square(L_c)
    idx_bad = {s: i for i, s in enumerate(sites_bad)}
    sub_bad = [idx_bad[s] for s in sites_open]
    H_bad_per = U_bad.conj().T @ build_periodic_HE(L_c + 1, E_c, HOPS_SQ) @ U_bad
    H_open_plus = U_open.conj().T @ build_open_HE_on_full_square(L_c, E_c, HOPS_SQ) @ U_open
    err_underpad = float(np.max(np.abs(H_bad_per[np.ix_(sub_bad, sub_bad)] - H_open_plus)))
    print(f"  [FAILING CONTROL 1] under-padded Z_{{L+1}}^2 submatrix error = {err_underpad:.4f} (>= 1.0, rejects!)")
    assert err_underpad >= 1.0 - 1e-12

    # FAILING CONTROL 2: Comparing against the N_+ SMALLEST eigenvalues instead of LARGEST
    M_c = L_c + 4
    U_per, _ = build_sym_basis_square(M_c)
    H_per_plus = U_per.conj().T @ build_periodic_HE(M_c, E_c, HOPS_SQ) @ U_per
    eigs_asc = np.sort(sla.eigvalsh(H_per_plus))
    Sq_plus = U_open.conj().T @ build_open_truncation(L_c, E_c, HOPS_SQ) @ U_open
    svals_sq_desc = np.sort(sla.eigvalsh(Sq_plus.conj().T @ Sq_plus))[::-1]
    N_p = len(sites_open)
    viol_smallest = float(np.max(svals_sq_desc - eigs_asc[:N_p][::-1]))
    print(f"  [FAILING CONTROL 2] interlacing vs N_+ smallest eigenvalues  = {viol_smallest:+.4f} (> 1.0, rejects!)")
    assert viol_smallest > 1.0


def check_part2_exterior_interlacing() -> None:
    print("\n[2] Lemma 15.5(2): Full-square exterior Cauchy interlacing on C \\ D")
    max_submat_err = 0.0
    max_viol = 0.0
    for L in (8, 12):
        M = L + 4
        # Index map from V_L to Z_M^2
        sub_idx = [x * M + y for x in range(L) for y in range(L)]
        qs = 2.0 * np.pi * np.arange(M) / M
        q1, q2 = np.meshgrid(qs, qs, indexing="ij")
        g_grid = np.exp(1j * q1) + np.exp(1j * q2) + np.exp(-1j * (q1 + q2))

        for E in (3.5 + 0.0j, -1.5 + 1.5j, 2.0 + 2.0j):
            M_per = build_periodic_HE(M, E, HOPS_MG)
            H_open = build_open_HE_on_full_square(L, E, HOPS_MG)
            submat_err = float(np.max(np.abs(M_per[np.ix_(sub_idx, sub_idx)] - H_open)))
            max_submat_err = max(max_submat_err, submat_err)

            T_open = build_open_truncation(L, E, HOPS_MG)
            svals_sq = np.sort(sla.eigvalsh(T_open.conj().T @ T_open))[::-1]
            eigs_per = np.sort(np.abs(g_grid.ravel() - E) ** 2)[::-1]
            viol = float(np.max(svals_sq - eigs_per[: L * L]))
            max_viol = max(max_viol, viol)

            # Check explicit exterior log bound
            _, logdet = np.linalg.slogdet(T_open)
            phi_VL = float(logdet / (L * L))
            delta_E = float(np.min(np.abs(g_grid - E)))  # exact lower bound on grid; check dense delta too
            # Dense 256x256 grid for true inf |g - E| on T^2
            qd = 2.0 * np.pi * np.arange(256) / 256
            qd1, qd2 = np.meshgrid(qd, qd, indexing="ij")
            delta_true = float(np.min(np.abs(np.exp(1j * qd1) + np.exp(1j * qd2) + np.exp(-1j * (qd1 + qd2)) - E)))
            assert delta_true > 0.2
            rhs_ext = float(np.sum(np.log(np.abs(g_grid - E))) / (L * L) - ((8 * L + 16) / (L * L)) * math.log(delta_true))
            assert phi_VL <= rhs_ext + 1e-12
            phi_g = varphi_g_quad(E)
            print(f"  L={L:2d}, E={str(E):>11s}: Phi_VL={phi_VL:.6f}, phi_g={phi_g:.6f}, rhs_bound={rhs_ext:.6f}, viol={viol:+.1e}")

    print(f"  max exterior submatrix err = {max_submat_err:.2e}, max interlacing viol = {max_viol:+.2e}")
    assert max_submat_err < 1e-14
    assert max_viol < 1e-13


def check_part3_walk_bound() -> None:
    print("\n[3] Lemma 15.5(3): Exterior |E| = 4 walk-count trace bound & |Phi_{V_L}(E) - varphi_g(E)| <= 12/L")
    for L in (8, 12, 16, 20):
        T = build_open_truncation(L, 0.0, HOPS_MG).real  # T_{V_L}(g) is real nonnegative
        P = np.eye(L * L)
        max_ratio_to_bound = 0.0
        m3_diff = 0.0
        for m in range(1, 13):
            P = P @ T
            tr_norm = float(np.trace(P) / (L * L))
            if m % 3 == 0:
                k = m // 3
                bulk_moment = float(math.factorial(3 * k) // (math.factorial(k) ** 3))
            else:
                bulk_moment = 0.0
            diff = bulk_moment - tr_norm
            bound = (4.0 * m / L) * (3.0 ** m)
            assert diff >= -1e-12, f"Walk count exceeded bulk at L={L}, m={m}: {diff}"
            assert diff <= bound + 1e-12, f"Walk bound failed at L={L}, m={m}: {diff} > {bound}"
            max_ratio_to_bound = max(max_ratio_to_bound, diff / bound)
            if m == 3:
                m3_diff = diff

        # Verify |Phi_{V_L}(E) - varphi_g(E)| <= 12/L at three points on |E| = 4
        max_pot_err = 0.0
        for E in (4.0 + 0.0j, 4.0j, 4.0 * np.exp(0.7j)):
            _, ld = np.linalg.slogdet(T - E * np.eye(L * L))
            phi_VL = float(ld / (L * L))
            phi_g = varphi_g_quad(E)
            err = abs(phi_VL - phi_g)
            max_pot_err = max(max_pot_err, err)
            assert err <= 12.0 / L + 1e-12
        print(
            f"  L={L:2d}: max_m(diff/bound)={max_ratio_to_bound:.4f} <= 1, "
            f"L*max_{{|E|=4}}|Phi_VL - phi_g|={L * max_pot_err:.4f} <= 12.0, "
            f"L*(bulk_m3 - tr_m3)={L * m3_diff:.4f}"
        )

    # FAILING CONTROL 3: At L = 12, assuming zero boundary walk loss at m = 3 fails by exact 6*(2L-1)/L^2
    L_c = 12
    T_c = build_open_truncation(L_c, 0.0, HOPS_MG).real
    tr3 = float(np.trace(T_c @ T_c @ T_c) / (L_c * L_c))
    loss3 = 6.0 - tr3
    exact_loss3 = 6.0 * (2 * L_c - 1) / (L_c * L_c)
    assert abs(loss3 - exact_loss3) < 1e-12
    print(f"  [FAILING CONTROL 3] zero-boundary-loss hypothesis at m=3, L=12: error = {loss3:.6f} (exact {exact_loss3:.6f}, rejects!)")
    assert loss3 > 0.5


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("M17 Part II - Verification of Lemma 15.5 (Cauchy Interlacing & |E| = 4 Walks)")
    print("=" * 78)
    check_part1_symmetric_interlacing()
    check_part2_exterior_interlacing()
    check_part3_walk_bound()
    print(f"\nALL LEMMA 15.5 CHECKS & FAILING CONTROLS PASSED in {time.perf_counter() - t0:.2f} s.")


if __name__ == "__main__":
    main()
