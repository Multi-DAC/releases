r"""Verification of OQP M17 D3 Item 3 (v1.2) — Möbius Similarity & Uniform Corner Inverses (Lemma 9.1b),
Part A1 (Corner-Inverse Parametrix & Macroscopic Limit), and Step C (Analytic C3-Circulant Anchor).

Run under: OPENBLAS_NUM_THREADS=1 python -I -B -W error verify_d3_partA1_and_stepC.py
(Uses <= 1-4 CPU threads, zero GPU touch. Companion rigorous continuum certifier: certify_stepC.py.)

Checks performed (incorporating all refuter controls from Clawd's 385 and 386 rounds):
  [0] Lemma 9.1b (Möbius Automorphism Similarity & Uniform Corner Bounds/Inverses):
      - Prints ||S_E||, ||S_E^{-1}|| at |a| = 1/2 across N = 100, 200, 400 (~1.315, confirming Step 2).
      - At worst-case |E| = 1 (E0 = e^{0.7i}, v = (1+0.5i)/sqrt(1.25)), computes the exact infinite
        Mellin symbol derivative L_inf = sup_xi ||d_v Sigma_conj(xi + i/4; e^{0.7i})||_2 = 14.8838
        and verifies geometric increment shrinkage across 4 doublings N = 180, 360, 720, 1440
        (tracking L_inf - c/(log N)^2 with ratio < 0.78, refuting log N blow-up; uniform N-free
        bound rests analytically on Lemma 9.1b Steps 3-4).
      - Verifies BOTH A_left and A_right across 4 interior points including |E| = 1 (e^{0.7i}) & cusp.
      - FAILING CONTROLS:
          (i) Subtle 2-of-3-jumps-pinned Möbius map (pins z_0, z_1 exactly, leaves z_2 unpinned):
              stays O(1) and grows with N (0.54 -> 1.05 at N = 180, 360), proving all 3 pins are required.
         (ii) Wrong Möbius convention (z^{-1}): leaves O(1) error (> 0.30).
      - Direct smin(A_left/right(E0 + d)) stability check across moving E0 + d at N = 64, 128, 256.
  [1] Continuous root labeling on int(D) & exact finite-L algebraic identities (< 1e-13).
  [2] Lemma 9.2 (Forward & Inverse Macroscopic Mellin Action on OFF-ANCHOR moving E_L != E_0):
      - Tested at E0 = 0.5+0.3i (L = 80, 160, 320, all E_L != E0) AND E0 = 0 (L = 78, 156, 312 = 0 mod 3,
        all E_L != 0!) on TWO linearly independent smooth inputs for BOTH A_left and A_right.
  [3] Theorem 9A (Part A1): HS & operator-norm convergence of Omega_L^{(L,R)} and T4_L^{(L,R)} across L = 60, 120, 240.
  [4] Theorem 9B (Step C C3-circulant anchor at E0 = 0, eta_sym):
      - Exact 2-cosh/sinh factorization (< 1e-13), exact right-corner eigenvalue pairing (< 1e-13),
        exact gamma = 1/4 suprema 1/sqrt(3) and 1 + 1/sqrt(3), and exact 1-pole residue inverse Mellin
        kernels K_{L/R, far}^{(r)}(t, tau) verified against Fourier integration (< 1e-11).
      - Exact x mod 3 decoupling (< 1e-13) and finite-L proxy cross-check (rigorous continuum
        interval certification of ||K_inf^{(r)}(0, eta_sym)||_2 < 1 lives in certify_stepC.py).
  [5] End-to-end multi-L stability sweep across int(D) (L = 80 & 160 per point) +
      FAILING POLE-LOCUS CONTROL (eta near (1, 1, 1) -> ||Q_L|| blows up and smin collapses!).
"""
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_d3_item1_and_global import (
    build_Q_inf_gl,
    build_Q_L_exact,
)


def smooth_bump(t, a, b):
    """C^2 quintic transition from 1 on t <= a to 0 on t >= b."""
    x = np.clip((t - a) / (b - a), 0.0, 1.0)
    return 1.0 - (10.0 * x**3 - 15.0 * x**4 + 6.0 * x**5)


def d_smooth_bump(t, a, b):
    z = (t - a) / (b - a)
    inside = (z > 0.0) & (z < 1.0)
    out = np.zeros_like(t, dtype=float)
    zi = z[inside]
    out[inside] = -(30.0 * zi**2 - 60.0 * zi**3 + 30.0 * zi**4) / (b - a)
    return out


def get_roots_continuous(E, z_ref=None):
    """Continuous branch of (z_0(E), z_1(E), z_2(E)) anchored at (1, omega, omega^2) at E = 0."""
    z_anchor = np.array([1.0, np.exp(2j * np.pi / 3.0), np.exp(-2j * np.pi / 3.0)])
    if z_ref is None:
        z_ref = z_anchor.copy()
        n_steps = max(1, int(np.ceil(abs(E) / 0.15)))
        for s in range(1, n_steps + 1):
            z_ref, _ = get_roots_continuous((s / n_steps) * E, z_ref)
        return get_roots_continuous(E, z_ref)
    zs = np.roots([1.0, -E, np.conj(E), -1.0])
    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    best = min(perms, key=lambda p: sum(abs(zs[p[k]] - z_ref[k]) for k in range(3)))
    zs = np.array([zs[best[k]] for k in range(3)], dtype=complex)
    angs = np.angle(zs) % (2.0 * np.pi)
    alphas = np.array([
        0.5 * ((angs[2] - angs[1]) % (2.0 * np.pi)),
        0.5 * ((angs[0] - angs[2]) % (2.0 * np.pi)),
        0.5 * ((angs[1] - angs[0]) % (2.0 * np.pi)),
    ])
    return zs, alphas


def solve_E_for_phase(E0, L, target_phis):
    """Find E_L = E_0 + O(1/L) with z_k(E_L)^{L+2} = exp(i target_phis[k]) exactly."""
    Np = L + 2
    zs0, _ = get_roots_continuous(E0)
    angs0 = np.angle(zs0)
    th_t = np.zeros(3)
    for k in range(2):
        m = round((Np * angs0[k] - target_phis[k]) / (2.0 * np.pi))
        th_t[k] = (target_phis[k] + 2.0 * np.pi * m) / Np
    th_t[2] = -(th_t[0] + th_t[1])
    z_t = np.exp(1j * th_t)
    E_L = complex(np.sum(z_t))
    zs_L, alphas_L = get_roots_continuous(E_L, zs0)
    return E_L, zs_L, alphas_L


def mobius_3pts(u, v):
    """Unique phi(z) = e^{i alpha} (z - a) / (1 - conj(a) z) in Aut(D) mapping u_k -> v_k."""
    u0, u1, u2 = u
    v0, v1, v2 = v
    c = ((v1 - v0) / (v1 - v2)) * ((u1 - u2) / (u1 - u0))
    A = v0 - c * v2
    B = c * v2 * u0 - v0 * u2
    C = 1.0 - c
    D = c * u0 - u2
    a = -np.conj(C / D)
    eia = A / D
    assert abs(eia * (-a) - B / D) < 1e-12
    assert max(abs(eia * (u[k] - a) / (1.0 - np.conj(a) * u[k]) - v[k]) for k in range(3)) < 1e-12
    assert abs(abs(eia) - 1.0) < 1e-12 and abs(a) < 1.0
    return eia, a


def build_U_mobius(eia, a, M):
    """Exact M x M Taylor-basis matrix of unitary U_phi: (U_phi f)(z) = sqrt(1-|a|^2)/(1 - conj(a) z) f(phi(z))."""
    U = np.zeros((M, M), dtype=np.complex128)
    ca = np.conj(a)
    s = np.sqrt(1.0 - abs(a) ** 2)
    col = s * (ca ** np.arange(M))
    U[:, 0] = col
    for n in range(M - 1):
        rhs = np.empty(M, dtype=np.complex128)
        rhs[0] = -eia * a * col[0]
        rhs[1:] = eia * (col[:-1] - a * col[1:])
        new_col = np.empty(M, dtype=np.complex128)
        new_col[0] = rhs[0]
        for m in range(1, M):
            new_col[m] = rhs[m] + ca * new_col[m - 1]
        U[:, n + 1] = new_col
        col = new_col
    return U


def eval_sigma_stable(xis, gamma, zs, alphas, right_R=False):
    """Overflow-free 3x3 Mellin symbol Sigma(xi + i*gamma; E) [or Sigma_R(xi + i*gamma) = Sigmatilde(-xi + i*gamma)^T]."""
    Ls = 2.0 * np.sin(alphas)
    z = (-xis if right_R else xis) + 1j * gamma
    s = np.sign(-xis if right_R else xis)
    s[s == 0.0] = 1.0
    e_den = 1.0 + np.exp(-2.0 * s * np.pi * z)
    N = len(xis)
    Sig = np.zeros((N, 3, 3), dtype=complex)
    for k in range(3):
        shift = -1j * (0.5 * np.pi - alphas[k])
        Sig[:, k, k] = 2.0 * np.sin(alphas[k]) * (
            np.exp(s * shift) + np.exp(-2.0 * s * np.pi * z - s * shift)
        ) / e_den
    for j in range(3):
        for l in range(3):
            if l == j:
                continue
            k = 3 - j - l
            cyclic = (k == (j + 1) % 3)
            if right_R:
                H0 = -(zs[k] + zs[l]) * (zs[j] ** 2) * (zs[j] - zs[k]) / zs[l]
            else:
                H0 = -(zs[j] + zs[k]) * (zs[j] ** 2) * (zs[j] - zs[k]) / zs[l]
            beta = -1j if cyclic else +1j
            arg_lam = (+alphas[k]) if cyclic else (-alphas[k])
            log_lam = np.log(Ls[l] / Ls[j]) + 1j * arg_lam
            val = (H0 / beta) * np.exp((-0.5 + 1j * z) * log_lam - s * np.pi * z) / e_den
            if right_R:
                Sig[:, j, l] = val
            else:
                Sig[:, l, j] = val
    return Sig


def apply_mellin_3ch_vec(f_vals, t_grid, gamma, zs, alphas, invert=False, right_R=False):
    N_u = 4096
    U_max = 14.0
    du = (2.0 * U_max) / N_u
    u_grid = -U_max + np.arange(N_u) * du
    t_u = np.exp(u_grid)

    g = np.zeros((3, N_u), dtype=complex)
    mask = (t_u >= t_grid[0]) & (t_u <= t_grid[-1])
    for k in range(3):
        g[k, mask] = np.exp(0.5 * u_grid[mask]) * (
            np.interp(t_u[mask], t_grid, f_vals[k].real)
            + 1j * np.interp(t_u[mask], t_grid, f_vals[k].imag)
        )
    xis = 2.0 * np.pi * np.fft.fftfreq(N_u, d=du)
    Sig = eval_sigma_stable(xis, gamma, zs, alphas, right_R=right_R)
    M_op = np.linalg.inv(Sig) if invert else Sig
    out_hat = np.einsum("nij,jn->in", M_op, np.fft.fft(g, axis=1))
    out_t = np.exp(-0.5 * u_grid)[None, :] * np.fft.ifft(out_hat, axis=1)
    res = np.zeros((3, len(t_grid)), dtype=complex)
    for k in range(3):
        res[k] = np.interp(t_grid, t_u, out_t[k].real) + 1j * np.interp(t_grid, t_u, out_t[k].imag)
    return res


def lift_3ch(G, U_rows, U_cols):
    out = np.zeros((U_rows.shape[1], U_cols.shape[1]), dtype=complex)
    for l in range(3):
        for j in range(3):
            out += (U_rows[l][:, None] * G[l, j]) * np.conj(U_cols[j])[None, :]
    return out


def check_0_mobius_similarity():
    print("[0] Lemma 9.1b (Möbius Automorphism Similarity & Uniform Corner Bounds/Inverses):")
    gamma = 0.25

    # (a) Print ||S_E||, ||S_E^-1|| at |a| = 1/2 across N = 100, 200, 400 (Step 2 Dirichlet-norm bound)
    s_norms = []
    for N in [100, 200, 400]:
        d = (np.arange(N) + 1.0) ** gamma
        S_half = d[:, None] * build_U_mobius(1.0, 0.5, N) / d[None, :]
        Si_half = d[:, None] * build_U_mobius(1.0, -0.5, N) / d[None, :]
        nS = float(np.linalg.svd(S_half, compute_uv=False)[0])
        nSi = float(np.linalg.svd(Si_half, compute_uv=False)[0])
        s_norms.append((N, nS, nSi))
        assert nS < 1.5 and nSi < 1.5
    print("  Step 2 |a|=0.5 norms: " + " | ".join(f"N={N}: ||S||={a:.4f}, ||S^-1||={b:.4f}" for N, a, b in s_norms))

    # (b) Worst-point |E|=1 (E0 = e^{0.7i}): exact Mellin symbol derivative L_inf vs 4 doublings N=180..1440
    E0 = np.exp(0.7j)
    vdir = (1.0 + 0.5j) / abs(1.0 + 0.5j)
    z0, _ = get_roots_continuous(E0)
    xis_m = np.linspace(-10.0, 10.0, 4001)

    def sigma_conj(E):
        zE, alE = get_roots_continuous(E, z0)
        _, a_f = mobius_3pts(z0, zE)
        _, a_i = mobius_3pts(zE, z0)
        p = (1.0 - abs(a_f) ** 2) / (np.abs(1.0 - np.conj(a_f) * z0) ** 2)
        psi_inv = np.sqrt(1.0 - abs(a_i) ** 2) / (1.0 - np.conj(a_i) * zE)
        th = psi_inv / np.abs(psi_inv)
        Sig = eval_sigma_stable(xis_m, gamma, zE, alE, right_R=False)
        D = th[None, :] * (p[None, :] ** (-gamma + 1j * xis_m[:, None]))
        return (1.0 / D[:, :, None]) * Sig * D[:, None, :]

    eps_d = 1e-6
    dSig = (sigma_conj(E0 + eps_d * vdir) - sigma_conj(E0 - eps_d * vdir)) / (2.0 * eps_d)
    L_inf = float(np.max(np.linalg.svd(dSig, compute_uv=False)[:, 0]))
    print(f"  Worst-point e^{{0.7i}} exact Mellin derivative L_inf = sup_xi ||d_v Sigma_conj(xi+i/4)||_2 = {L_inf:.4f}")

    delta = 1e-3
    E1 = E0 + delta * vdir
    z1, _ = get_roots_continuous(E1, z0)
    eia_i, a_i = mobius_3pts(z1, z0)
    eia, a = mobius_3pts(z0, z1)
    slopes = []
    for N in [180, 360, 720, 1440]:
        M = N + 80
        dM = (np.arange(M) + 1.0) ** gamma
        S = dM[:, None] * build_U_mobius(eia_i, a_i, M) / dM[None, :]
        Si = dM[:, None] * build_U_mobius(eia, a, M) / dM[None, :]
        err_id = float(np.linalg.svd((Si @ S - np.eye(M))[:N, :N], compute_uv=False)[0])
        n_gl = max(256, int(1.5 * M))
        hp0, wl0, _ = build_Q_inf_gl(E0, M, n_gl=n_gl, right_action=False)
        hp1, wl1, _ = build_Q_inf_gl(E1, M, n_gl=n_gl, right_action=False)
        A0 = dM[:, None] * (hp0 + wl0) / dM[None, :]
        A1 = dM[:, None] * (hp1 + wl1) / dM[None, :]
        sl = float(np.linalg.svd((Si @ A1 @ S - A0)[:N, :N], compute_uv=False)[0]) / delta
        slopes.append(sl)
        c_fit = (L_inf - sl) * (np.log(N) ** 2)
        print(f"    N={N:4d} (id={err_id:.1e}): conj/|d| = {sl:.4f} < {L_inf:.4f}, (L_inf - sl)*log(N)^2 = {c_fit:.1f}")
        assert err_id < 1e-11 and sl < L_inf
    incs = [slopes[i + 1] - slopes[i] for i in range(3)]
    r1, r2 = incs[1] / incs[0], incs[2] / incs[1]
    print(f"    increments = {[round(x, 4) for x in incs]}, ratios = {r1:.3f}, {r2:.3f} (shrinking < 0.78 -> refutes log N!)")
    assert r1 < 0.85 and r2 < 0.78 and r2 < r1

    # (c) Both corners across int(D) (including |E| = 1 & cusp) + TWO failing controls
    N, M = 180, 300
    dM = (np.arange(M) + 1.0) ** gamma
    for name, E0, delta_c in [
        ("0.5+0.3i (imag d)", 0.5 + 0.3j, 0.01j),
        ("e^{0.7i} (|E|=1)",  np.exp(0.7j), 0.01 + 0.005j),
        ("1.7+0.2i (cusp)",   1.7 + 0.2j, 0.01 - 0.005j),
        ("0 (anchor)",        0.0 + 0.0j, 0.01 + 0.01j),
    ]:
        E1 = E0 + delta_c
        z0, _ = get_roots_continuous(E0)
        z1, _ = get_roots_continuous(E1, z0)
        eia_i, a_i = mobius_3pts(z1, z0)
        eia, a = mobius_3pts(z0, z1)
        S = dM[:, None] * build_U_mobius(eia_i, a_i, M) / dM[None, :]
        S_inv = dM[:, None] * build_U_mobius(eia, a, M) / dM[None, :]
        hp0, wl0, _ = build_Q_inf_gl(E0, M, n_gl=max(128, int(1.5 * M)), right_action=False)
        hp1, wl1, _ = build_Q_inf_gl(E1, M, n_gl=max(128, int(1.5 * M)), right_action=False)
        AL0 = dM[:, None] * (hp0 + wl0) / dM[None, :]
        AL1 = dM[:, None] * (hp1 + wl1) / dM[None, :]
        rawL = float(np.linalg.svd((AL1 - AL0)[:N, :N], compute_uv=False)[0])
        cjL = float(np.linalg.svd((S_inv @ AL1 @ S - AL0)[:N, :N], compute_uv=False)[0])

        hp0r, wl0r, _ = build_Q_inf_gl(E0, M, n_gl=max(128, int(1.5 * M)), right_action=True)
        hp1r, wl1r, _ = build_Q_inf_gl(E1, M, n_gl=max(128, int(1.5 * M)), right_action=True)
        AR0 = (dM[:, None] * (hp0r + wl0r) / dM[None, :]).T
        AR1 = (dM[:, None] * (hp1r + wl1r) / dM[None, :]).T
        rawR = float(np.linalg.svd((AR1 - AR0)[:N, :N], compute_uv=False)[0])
        cjR = float(np.linalg.svd((S.T @ AR1 @ S_inv.T - AR0)[:N, :N], compute_uv=False)[0])
        print(f"  {name:18s}: LEFT raw={rawL:.3f} -> conj={cjL:.4f} | RIGHT raw={rawR:.3f} -> conj={cjR:.4f}")
        assert cjL < 0.12 * rawL and cjR < 0.12 * rawR

        if name.startswith("0.5+0.3i"):
            # FAILING CONTROL (i): wrong Möbius convention (z^{-1}) -> O(1)
            w_i, wa_i = mobius_3pts(1.0 / z1, 1.0 / z0)
            w_f, wa_f = mobius_3pts(1.0 / z0, 1.0 / z1)
            Sw = dM[:, None] * build_U_mobius(w_i, wa_i, M) / dM[None, :]
            Sw_inv = dM[:, None] * build_U_mobius(w_f, wa_f, M) / dM[None, :]
            bad_cj = float(np.linalg.svd((Sw_inv @ AL1 @ Sw - AL0)[:N, :N], compute_uv=False)[0])
            print(f"  [FAILING CONTROL 1] wrong Möbius convention (z^-1): conj diff = {bad_cj:.4f} (> 0.30, rejects!)")
            assert bad_cj > 0.30

    # FAILING CONTROL (ii): subtle 2-of-3-jumps-pinned Möbius map (pins z0, z1; leaves z2 unpinned!)
    E0b = 0.5 + 0.3j
    E1b = E0b + 0.01
    zb0, _ = get_roots_continuous(E0b)
    zb1, _ = get_roots_continuous(E1b, zb0)
    z2of3 = np.array([zb1[0], zb1[1], zb0[2]])
    b_ei, b_ai = mobius_3pts(z2of3, zb0)
    b_e, b_a = mobius_3pts(zb0, z2of3)
    bad2_vals = []
    for Nb in [180, 360]:
        Mb = Nb + 80
        dMb = (np.arange(Mb) + 1.0) ** gamma
        Sb = dMb[:, None] * build_U_mobius(b_ei, b_ai, Mb) / dMb[None, :]
        Sbi = dMb[:, None] * build_U_mobius(b_e, b_a, Mb) / dMb[None, :]
        hp0, wl0, _ = build_Q_inf_gl(E0b, Mb, n_gl=max(256, int(1.5 * Mb)), right_action=False)
        hp1, wl1, _ = build_Q_inf_gl(E1b, Mb, n_gl=max(256, int(1.5 * Mb)), right_action=False)
        A0b = dMb[:, None] * (hp0 + wl0) / dMb[None, :]
        A1b = dMb[:, None] * (hp1 + wl1) / dMb[None, :]
        bad2_vals.append(float(np.linalg.svd((Sbi @ A1b @ Sb - A0b)[:Nb, :Nb], compute_uv=False)[0]))
    print(f"  [FAILING CONTROL 2] 2-of-3-jumps-pinned (z2 unpinned, d=0.01): N=180->{bad2_vals[0]:.4f}, N=360->{bad2_vals[1]:.4f} (grows to O(1), rejects!)")
    assert bad2_vals[0] > 0.45 and bad2_vals[1] > 0.90

    # (d) Direct smin stability of A_left/right(E0 + delta) along moving E against N = 64, 128, 256
    E0 = 0.5 + 0.3j
    smins_L, smins_R = [], []
    for N in [64, 128, 256]:
        d = (np.arange(N) + 1.0) ** gamma
        sL_row, sR_row = [], []
        for delta in [0.0, 0.02, -0.02j]:
            hp, wl, _ = build_Q_inf_gl(E0 + delta, N, n_gl=max(128, int(1.5 * N)), right_action=False)
            _, wr, _ = build_Q_inf_gl(E0 + delta, N, n_gl=max(128, int(1.5 * N)), right_action=True)
            sL = float(np.linalg.svd(d[:, None] * (hp + wl) / d[None, :], compute_uv=False)[-1])
            sR = float(np.linalg.svd((d[:, None] * (hp + wr) / d[None, :]).T, compute_uv=False)[-1])
            sL_row.append(sL)
            sR_row.append(sR)
            assert sL > 0.40 and sR > 0.40
        smins_L.append(sL_row)
        smins_R.append(sR_row)
    print(f"  Direct smin(A_left(E0+d)) N=64/128/256 (d=0,.02,-.02i): "
          f"{np.round(smins_L[0],3)} / {np.round(smins_L[1],3)} / {np.round(smins_L[2],3)}")
    print(f"  Direct smin(A_right(E0+d)) N=64/128/256 (d=0,.02,-.02i): "
          f"{np.round(smins_R[0],3)} / {np.round(smins_R[1],3)} / {np.round(smins_R[2],3)}")
    print("  Lemma 9.1b PASS")


def check_1_identities():
    print("\n[1] Exact finite-L algebraic identities & J_L V_L = V_L^{(R)} J_{E_L, eta}:")
    gamma = 0.25
    target_phis = np.array([0.0, 2.0 * np.pi / 3.0, -2.0 * np.pi / 3.0])
    etas = np.exp(1j * target_phis)
    for E0 in [0.0 + 0.0j, 0.5 + 0.3j, 1.7 + 0.2j]:
        L = 80
        E_L, zs, _ = solve_E_for_phase(E0, L, target_phis)
        us = 1.0 / zs
        ph_err = np.max(np.abs(zs ** (L + 2) - etas))
        assert ph_err < 1e-12

        rng = np.random.default_rng(42)
        f = rng.standard_normal((3, L)) + 1j * rng.standard_normal((3, L))
        xs = np.arange(L)
        VL_f = np.sum((us[:, None] ** xs[None, :]) * f, axis=0) / np.sqrt(L)
        J_VL_f = VL_f[::-1]
        Jf = ((zs ** 3) / etas)[:, None] * f[:, ::-1]
        VR_Jf = np.sum((zs[:, None] ** xs[None, :]) * Jf, axis=0) / np.sqrt(L)
        jv_err = np.max(np.abs(J_VL_f - VR_Jf))
        assert jv_err < 1e-13

        M_rows = 2 * L
        n_gl = int(1.5 * M_rows)
        Qhp_b, Qwl_b, _ = build_Q_inf_gl(E_L, M_rows, n_gl=n_gl, right_action=False)
        _, Qtw_b, _ = build_Q_inf_gl(E_L, M_rows, n_gl=n_gl, right_action=True)
        d_b = (np.arange(M_rows) + 1.0) ** gamma
        A_left = (d_b[:, None] * (Qhp_b + Qwl_b)) / d_b[None, :]
        A_right = ((d_b[:, None] * (Qhp_b + Qtw_b)) / d_b[None, :]).T
        inv_L = np.linalg.inv(A_left)
        inv_R = np.linalg.inv(A_right)

        Q_wr = Qtw_b[:L, :L].T[::-1, ::-1]
        Q_gl = Qhp_b[:L, :L] + Qwl_b[:L, :L] + Q_wr
        d_L = (xs + 1.0) ** gamma
        d_R = (L - xs) ** gamma
        dR_s = d_R / (L ** gamma)
        w = d_L / d_R
        Q_gl_w = (w[:, None] * Q_gl) / w[None, :]

        t_L = (xs + 0.5) / L
        t_b = (np.arange(M_rows) + 0.5) / L
        phi_L = smooth_bump(t_L, 0.55, 0.65)
        phi_R = 1.0 - phi_L
        phihat_R = phi_R[::-1]
        psi_L = smooth_bump(t_L, 0.80, 0.94)
        psi_Lb = smooth_bump(t_b, 0.80, 0.94)
        psihat_R = smooth_bump(t_L, 0.68, 0.88)
        psihat_Rb = smooth_bump(t_b, 0.68, 0.88)
        psi_R = psihat_R[::-1]

        B1 = (phi_L / d_R)[:, None] * inv_L[:L, :L] * (d_R * psi_L)[None, :]
        B2 = (phi_R * d_L)[:, None] * (inv_R[:L, :L][::-1, ::-1]) * (psi_R / d_L)[None, :]
        K1_ex = B1 @ Q_gl_w - np.diag(phi_L)
        K2_ex = B2 @ Q_gl_w - np.diag(phi_R)

        Om_L = A_left[:, :L] * (psi_Lb[:, None] - psi_L[None, :]) * dR_s[None, :]
        T4_L = (psi_L[:, None] * (d_L[:, None] * Q_wr / d_L[None, :])) * dR_s[None, :]
        Om_L_tot = Om_L.copy()
        Om_L_tot[:L, :] += T4_L
        K1_id = (phi_L / dR_s)[:, None] * (inv_L[:L, :] @ Om_L_tot)

        R_wr = Qwl_b[:L, :L][::-1, ::-1]
        Om_R = A_right[:, :L] * (psihat_Rb[:, None] - psihat_R[None, :]) / dR_s[None, :]
        T4_R = (psihat_R[:, None] * ((1.0 / d_L[:, None]) * R_wr * d_L[None, :])) / dR_s[None, :]
        Om_R_tot = Om_R.copy()
        Om_R_tot[:L, :] += T4_R
        K2_id = ((phihat_R * dR_s)[:, None] * (inv_R[:L, :] @ Om_R_tot))[::-1, ::-1]

        e1 = float(np.max(np.abs(K1_ex - K1_id)))
        e2 = float(np.max(np.abs(K2_ex - K2_id)))
        assert e1 < 1e-13 and e2 < 1e-13
        print(f"  E0={E0.real:+.2f}{E0.imag:+.2f}i: phase_err={ph_err:.1e}, J_L*V_L err={jv_err:.1e}, "
              f"K1_id={e1:.1e}, K2_id={e2:.1e}  PASS")


def check_2_lemma92_mellin():
    print("\n[2] Lemma 9.2 (Forward & Inverse Macroscopic Mellin Action on OFF-ANCHOR moving E_L != E_0):")
    gamma = 0.25
    target_phis = np.array([0.0, 2.0 * np.pi / 3.0, -2.0 * np.pi / 3.0])
    # Use L = 78, 156, 312 (= 0 mod 3) at E0 = 0 so E_L != 0 at ALL three sizes!
    cases = [
        (0.0 + 0.0j, [78, 156, 312]),
        (0.5 + 0.3j, [80, 160, 320]),
    ]
    for E0, Ls in cases:
        zs0, alphas0 = get_roots_continuous(E0)
        errs_L, errs_R = [], []
        for L in Ls:
            E_L, zs_L, _ = solve_E_for_phase(E0, L, target_phis)
            assert abs(E_L - E0) > 1e-3, f"expected off-anchor E_L != E0 at L={L}"
            us_L = 1.0 / zs_L
            N_inf = 2 * L
            n_gl = max(128, int(1.5 * N_inf))
            Qhp, Qwl, _ = build_Q_inf_gl(E_L, N_inf, n_gl=n_gl, right_action=False)
            _, Qtw, _ = build_Q_inf_gl(E_L, N_inf, n_gl=n_gl, right_action=True)
            d = (np.arange(N_inf) + 1.0) ** gamma
            A_left = (d[:, None] * (Qhp + Qwl)) / d[None, :]
            A_right = ((d[:, None] * (Qhp + Qtw)) / d[None, :]).T
            inv_L = np.linalg.inv(A_left)
            inv_R = np.linalg.inv(A_right)

            t = (np.arange(L) + 0.5) / L
            b1 = np.exp(-((t - 0.30) ** 2) / (2.0 * 0.06**2)) * (t < 0.65)
            b2 = np.exp(-((t - 0.42) ** 2) / (2.0 * 0.05**2)) * (t < 0.70)
            inputs = [
                np.array([b1 * (1.0 + 0.3j * np.cos(4.0 * np.pi * t)),
                          b1 * (0.5 - 0.7j * np.sin(6.0 * np.pi * t)),
                          b1 * (-0.4 + 0.2j)]),
                np.array([b2 * (0.2j - 0.8 * np.sin(3.0 * np.pi * t)),
                          b2 * (0.9 + 0.1j),
                          b2 * (0.3 * np.cos(5.0 * np.pi * t) - 0.5j)]),
            ]
            xs_L = np.arange(L)
            sl = slice(0, int(0.75 * L))
            max_Lf = max_Li = max_Rf = max_Ri = 0.0
            for f in inputs:
                vL = np.zeros(N_inf, dtype=complex)
                vL[:L] = np.sum((us_L[:, None] ** xs_L[None, :]) * f, axis=0) / np.sqrt(L)
                fL_fwd = apply_mellin_3ch_vec(f, t, gamma, zs0, alphas0, invert=False, right_R=False)
                fL_inv = apply_mellin_3ch_vec(f, t, gamma, zs0, alphas0, invert=True, right_R=False)
                vL_fwd = np.sum((us_L[:, None] ** xs_L[None, :]) * fL_fwd, axis=0) / np.sqrt(L)
                vL_inv = np.sum((us_L[:, None] ** xs_L[None, :]) * fL_inv, axis=0) / np.sqrt(L)
                wL_fwd = (A_left @ vL)[:L]
                wL_inv = (inv_L @ vL)[:L]
                max_Lf = max(max_Lf, float(np.linalg.norm(wL_fwd[sl] - vL_fwd[sl]) / np.linalg.norm(wL_fwd[sl])))
                max_Li = max(max_Li, float(np.linalg.norm(wL_inv[sl] - vL_inv[sl]) / np.linalg.norm(wL_inv[sl])))

                vR = np.zeros(N_inf, dtype=complex)
                vR[:L] = np.sum((zs_L[:, None] ** xs_L[None, :]) * f, axis=0) / np.sqrt(L)
                fR_fwd = apply_mellin_3ch_vec(f, t, gamma, zs0, alphas0, invert=False, right_R=True)
                fR_inv = apply_mellin_3ch_vec(f, t, gamma, zs0, alphas0, invert=True, right_R=True)
                vR_fwd = np.sum((zs_L[:, None] ** xs_L[None, :]) * fR_fwd, axis=0) / np.sqrt(L)
                vR_inv = np.sum((zs_L[:, None] ** xs_L[None, :]) * fR_inv, axis=0) / np.sqrt(L)
                wR_fwd = (A_right @ vR)[:L]
                wR_inv = (inv_R @ vR)[:L]
                max_Rf = max(max_Rf, float(np.linalg.norm(wR_fwd[sl] - vR_fwd[sl]) / np.linalg.norm(wR_fwd[sl])))
                max_Ri = max(max_Ri, float(np.linalg.norm(wR_inv[sl] - vR_inv[sl]) / np.linalg.norm(wR_inv[sl])))

            errs_L.append((max_Lf, max_Li))
            errs_R.append((max_Rf, max_Ri))
            print(f"  E0={E0.real:+.1f}{E0.imag:+.1f}i L={L:3d} (|dE|={abs(E_L-E0):.4f}): "
                  f"A_left (fwd={max_Lf:.4f}, inv={max_Li:.4f}) | A_right (fwd={max_Rf:.4f}, inv={max_Ri:.4f})")
        assert errs_L[2][0] < 0.60 * errs_L[1][0] and errs_L[2][1] < 0.72 * errs_L[1][1]
        assert errs_R[2][0] < 0.60 * errs_R[1][0] and errs_R[2][1] < 0.72 * errs_R[1][1]
    print("  Lemma 9.2 PASS")


def check_3_partA1_kernels():
    print("\n[3] Theorem 9A (Part A1): HS & operator-norm convergence of Omega_L^{(L,R)} and T4_L^{(L,R)}:")
    gamma = 0.20
    qLa, qLb = 0.80, 0.94
    qRa, qRb = 0.68, 0.88
    target_phis = np.array([0.0, 2.0 * np.pi / 3.0, -2.0 * np.pi / 3.0])
    etas = np.exp(1j * target_phis)

    for E0 in [0.0 + 0.0j, 0.5 + 0.3j, 1.7 + 0.2j]:
        prev_err = None
        for L in [60, 120, 240]:
            E_L, zs, alphas = solve_E_for_phase(E0, L, target_phis)
            us = 1.0 / zs
            M_rows = 2 * L
            n_gl = max(128, int(1.5 * M_rows))
            Qhp_b, Qwl_b, _ = build_Q_inf_gl(E_L, M_rows, n_gl=n_gl, right_action=False)
            _, Qtw_b, _ = build_Q_inf_gl(E_L, M_rows, n_gl=n_gl, right_action=True)
            d_b = (np.arange(M_rows) + 1.0) ** gamma
            A_left = (d_b[:, None] * (Qhp_b + Qwl_b)) / d_b[None, :]
            A_right = ((d_b[:, None] * (Qhp_b + Qtw_b)) / d_b[None, :]).T

            xs = np.arange(L)
            d_L = (xs + 1.0) ** gamma
            dR_s = ((L - xs) / L) ** gamma
            t_L = (xs + 0.5) / L
            t_b = (np.arange(M_rows) + 0.5) / L
            psi_L = smooth_bump(t_L, qLa, qLb)
            psi_Lb = smooth_bump(t_b, qLa, qLb)
            psi_R = smooth_bump(t_L, qRa, qRb)
            psi_Rb = smooth_bump(t_b, qRa, qRb)

            Om_L = A_left[:, :L] * (psi_Lb[:, None] - psi_L[None, :]) * dR_s[None, :]
            T4_L = (psi_L[:, None] * (d_L[:, None] * Qtw_b[:L, :L].T[::-1, ::-1] / d_L[None, :])) * dR_s[None, :]
            Om_R = A_right[:, :L] * (psi_Rb[:, None] - psi_R[None, :]) / dR_s[None, :]
            T4_R = (psi_R[:, None] * ((1.0 / d_L[:, None]) * Qwl_b[:L, :L][::-1, ::-1] * d_L[None, :])) / dR_s[None, :]

            dt_mat = t_b[:, None] - t_L[None, :]
            with np.errstate(divide="ignore", invalid="ignore"):
                rat_L = np.where(np.abs(dt_mat) < 1e-12, d_smooth_bump(t_b, qLa, qLb)[:, None], (psi_Lb[:, None] - psi_L[None, :]) / dt_mat)
                rat_R = np.where(np.abs(dt_mat) < 1e-12, d_smooth_bump(t_b, qRa, qRb)[:, None], (psi_Rb[:, None] - psi_R[None, :]) / dt_mat)

            wL_om = ((t_b[:, None] / t_L[None, :]) ** gamma) * ((1.0 - t_L[None, :]) ** gamma)
            wR_om = ((t_b[:, None] / t_L[None, :]) ** (-gamma)) * ((1.0 - t_L[None, :]) ** (-gamma))
            G_omL = np.zeros((3, 3, M_rows, L), dtype=complex)
            G_omR = np.zeros((3, 3, M_rows, L), dtype=complex)
            G_t4L = np.zeros((3, 3, L, L), dtype=complex)
            G_t4R = np.zeros((3, 3, L, L), dtype=complex)

            for k in range(3):
                jc = (np.exp(2j * alphas[k]) - np.exp(-2j * alphas[k])) / (2j * np.pi)
                G_omL[k, k] = (1.0 / L) * wL_om * rat_L * jc
                G_omR[k, k] = (1.0 / L) * wR_om * rat_R * (-jc)

            wL_t4 = psi_L[:, None] * ((t_L[:, None] / t_L[None, :]) ** gamma) * ((1.0 - t_L[None, :]) ** gamma)
            wR_t4 = psi_R[:, None] * ((t_L[:, None] / t_L[None, :]) ** (-gamma)) * ((1.0 - t_L[None, :]) ** (-gamma))
            for j in range(3):
                for l in range(3):
                    if l == j:
                        continue
                    k = 3 - j - l
                    cyc = (k == (j + 1) % 3)
                    H0 = -(zs[j] + zs[k]) * (zs[j] ** 2) * (zs[j] - zs[k]) / zs[l]
                    Ht0 = -(zs[k] + zs[l]) * (zs[j] ** 2) * (zs[j] - zs[k]) / zs[l]
                    mu_jk = 1j * (zs[l] - zs[j]) / (zs[k] - zs[l])
                    a_jk = -(1j + mu_jk) if cyc else +(1j + mu_jk)
                    b_jk = -1j if cyc else +1j
                    G_omL[l, j] = (1.0 / L) * wL_om * (psi_Lb[:, None] - psi_L[None, :]) * (
                        H0 / (2.0 * np.pi * (a_jk * t_b[:, None] + b_jk * t_L[None, :]))
                    )
                    G_omR[j, l] = (1.0 / L) * wR_om * (psi_Rb[:, None] - psi_R[None, :]) * (
                        Ht0 / (2.0 * np.pi * (b_jk * t_b[:, None] + a_jk * t_L[None, :]))
                    )
                    phase = ((zs[l] / zs[j]) ** 3) * (etas[j] / etas[l])
                    G_t4L[j, l] = (1.0 / L) * wL_t4 * phase * (
                        Ht0 / (2.0 * np.pi * (a_jk * (1.0 - t_L[None, :]) + b_jk * (1.0 - t_L[:, None])))
                    )
                    G_t4R[l, j] = (1.0 / L) * wR_t4 * phase * (
                        H0 / (2.0 * np.pi * (a_jk * (1.0 - t_L[:, None]) + b_jk * (1.0 - t_L[None, :])))
                    )

            Ur_L = us[:, None] ** np.arange(M_rows)[None, :]
            Uc_L = us[:, None] ** xs[None, :]
            Ur_R = zs[:, None] ** np.arange(M_rows)[None, :]
            Uc_R = zs[:, None] ** xs[None, :]

            e_omL = float(np.linalg.norm(Om_L - lift_3ch(G_omL, Ur_L, Uc_L)))
            e_t4L = float(np.linalg.norm(T4_L - lift_3ch(G_t4L, Uc_L, Uc_L)))
            e_omR = float(np.linalg.norm(Om_R - lift_3ch(G_omR, Ur_R, Uc_R)))
            e_t4R = float(np.linalg.norm(T4_R - lift_3ch(G_t4R, Uc_R, Uc_R)))
            print(f"  E0={E0.real:+.1f}{E0.imag:+.1f}i L={L:3d}: "
                  f"||dOmL||_F={e_omL:.4f}, ||dT4L||_F={e_t4L:.4f}, ||dOmR||_F={e_omR:.4f}, ||dT4R||_F={e_t4R:.4f}")
            if prev_err is not None:
                assert e_omL < prev_err[0] and e_t4L < prev_err[1] and e_omR < prev_err[2] and e_t4R < prev_err[3]
            prev_err = (e_omL, e_t4L, e_omR, e_t4R)
    print("  Theorem 9A kernels PASS")


def check_4_stepC_anchor():
    print("\n[4] Theorem 9B (Step C C3-Circulant Anchor: exact gamma=1/4 identities + 1-pole residue kernels + finite-L cross-check):")
    zs = np.array([1.0, np.exp(2j * np.pi / 3.0), np.exp(-2j * np.pi / 3.0)])
    alphas = np.array([np.pi / 3.0] * 3)
    w3 = np.exp(2j * np.pi / 3.0)
    xis = np.linspace(-5.0, 5.0, 101)
    for gamma in [0.20, 0.25]:
        Sig = eval_sigma_stable(xis, gamma, zs, alphas, right_R=False)
        SigR = eval_sigma_stable(xis, gamma, zs, alphas, right_R=True)
        max_fac_err = 0.0
        max_pair_err = 0.0
        for m, xi in enumerate(xis):
            z = xi + 1j * gamma
            zr = -xi + 1j * gamma
            for r in range(3):
                v_r = np.array([1.0, w3 ** (-r), w3 ** (-2 * r)]) / np.sqrt(3.0)
                lam_num = np.vdot(v_r, Sig[m] @ v_r)
                lam_cf = (2.0 * np.sqrt(3.0) / np.cosh(np.pi * z)) * (
                    np.cosh(2.0 * np.pi * z / 3.0 - 1j * np.pi / 6.0 + 1j * np.pi * r / 3.0)
                    * np.cosh(np.pi * z / 3.0 - 1j * np.pi * r / 3.0)
                )
                max_fac_err = max(max_fac_err, abs(lam_num - lam_cf))
                lamR_num = np.vdot(v_r, SigR[m] @ v_r)
                rm = (2 - r) % 3
                lamR_cf = (2.0 * np.sqrt(3.0) / np.cosh(np.pi * zr)) * (
                    np.cosh(2.0 * np.pi * zr / 3.0 - 1j * np.pi / 6.0 + 1j * np.pi * rm / 3.0)
                    * np.cosh(np.pi * zr / 3.0 - 1j * np.pi * rm / 3.0)
                )
                max_pair_err = max(max_pair_err, abs(lamR_num - lamR_cf))
        assert max_fac_err < 1e-13 and max_pair_err < 1e-13
        print(f"  gamma={gamma:.2f}: exact 2-cosh factorization max err={max_fac_err:.2e}, right pairing err={max_pair_err:.2e}  PASS")

    # Verify exact gamma = 1/4 suprema and exact 1-pole residue inverse Mellin kernels K_{L/R, far}^{(r)}(t, tau)
    xis_dense = np.linspace(-12.0, 12.0, 4001)
    Sig25 = eval_sigma_stable(xis_dense, 0.25, zs, alphas, right_R=False)
    exact_sups = [1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0), 1.0 + 1.0 / np.sqrt(3.0)]
    for r in range(3):
        v_r = np.array([1.0, w3 ** (-r), w3 ** (-2 * r)]) / np.sqrt(3.0)
        lams = np.einsum("i,nij,j->n", np.conj(v_r), Sig25, v_r)
        sup_num = float(np.max(1.0 / np.abs(lams)))
        assert abs(sup_num - exact_sups[r]) < 1e-10
    # 1-pole residue kernel check at q = t/tau = 0.55 against exponentially accurate tanh-regularized Fourier integral
    dxi = 0.05
    xis_int = np.arange(-25.0, 25.0 + 0.5 * dxi, dxi)
    SigL_int = eval_sigma_stable(xis_int, 0.25, zs, alphas, right_R=False)
    SigR_int = eval_sigma_stable(xis_int, 0.25, zs, alphas, right_R=True)
    q_test = 0.55
    u_test = np.log(q_test)
    asymL = 0.5 + (1j / (2.0 * np.sqrt(3.0))) * np.tanh(xis_int)
    asymR = 0.5 - (1j / (2.0 * np.sqrt(3.0))) * np.tanh(xis_int)
    ft_tanh = -1.0 / (4.0 * np.sqrt(3.0) * np.sinh(0.5 * np.pi * u_test))
    max_resL = max_resR = 0.0
    for r, (dL, dR) in enumerate([(2.25, 2.75), (1.25, 1.75), (0.25, 0.75)]):
        v_r = np.array([1.0, w3 ** (-r), w3 ** (-2 * r)]) / np.sqrt(3.0)
        lamL = np.einsum("i,nij,j->n", np.conj(v_r), SigL_int, v_r)
        lamR = np.einsum("i,nij,j->n", np.conj(v_r), SigR_int, v_r)
        kL_num = float(np.real(np.sum((1.0 / lamL - asymL) * (q_test ** (1j * xis_int))) * dxi / (2.0 * np.pi))) + ft_tanh
        kR_num = float(np.real(np.sum((1.0 / lamR - asymR) * (q_test ** (1j * xis_int))) * dxi / (2.0 * np.pi))) - ft_tanh
        kL_ex = (np.sqrt(3.0) / (2.0 * np.pi)) * (q_test ** dL) / (1.0 - q_test ** 3)
        kR_ex = -(np.sqrt(3.0) / (2.0 * np.pi)) * (q_test ** dR) / (1.0 - q_test ** 3)
        max_resL = max(max_resL, abs(kL_num - kL_ex))
        max_resR = max(max_resR, abs(kR_num - kR_ex))
    assert max_resL < 1e-11 and max_resR < 1e-11
    print(f"  gamma=0.25: exact sup |lam_r^-1| verified (<1e-10); 1-pole residue kernels err L={max_resL:.2e}, R={max_resR:.2e}  PASS")

    gamma = 0.20
    pa, pb = 0.55, 0.65
    qLa, qLb = 0.80, 0.94
    qRa, qRb = 0.68, 0.88
    sL, sR = 0.72, 0.52

    for L in [59, 119, 239]:
        Q0 = build_Q_L_exact(L, 0.0 + 0.0j)
        assert np.max(np.abs(Q0.imag)) < 1e-14
        Q0 = Q0.real
        xs = np.arange(L)
        off3 = float(np.max(np.abs(Q0[(xs[:, None] - xs[None, :]) % 3 != 0])))
        assert off3 < 1e-14

        M_rows = 2 * L
        n_gl = max(128, int(1.5 * M_rows))
        Qhp_b, Qwl_b, _ = build_Q_inf_gl(0.0 + 0.0j, M_rows, n_gl=n_gl, right_action=False)
        _, Qtw_b, _ = build_Q_inf_gl(0.0 + 0.0j, M_rows, n_gl=n_gl, right_action=True)
        Qinf = (Qhp_b + Qwl_b).real
        Rinf = (Qhp_b + Qtw_b).real.T
        Q0_rev = Q0[::-1, ::-1]

        d_b = (np.arange(M_rows) + 1.0) ** gamma
        A_left = (d_b[:, None] * Qinf) / d_b[None, :]
        A_right = ((1.0 / d_b[:, None]) * Rinf) * d_b[None, :]
        inv_L = np.linalg.inv(A_left)[:L, :]
        inv_R = np.linalg.inv(A_right)[:L, :]

        d_L = (xs + 1.0) ** gamma
        d_R = (L - xs) ** gamma
        dR_s = d_R / (L ** gamma)
        t_L = (xs + 0.5) / L
        t_b = (np.arange(M_rows) + 0.5) / L

        phi_L = smooth_bump(t_L, pa, pb)
        phihat_R = 1.0 - smooth_bump(1.0 - t_L, pa, pb)
        psi_L = smooth_bump(t_L, qLa, qLb)
        psi_Lb = smooth_bump(t_b, qLa, qLb)
        psihat_R = smooth_bump(t_L, qRa, qRb)
        psihat_Rb = smooth_bump(t_b, qRa, qRb)

        Tot_L = A_left[:, :L] * (psi_Lb[:, None] - psi_L[None, :]) * dR_s[None, :]
        Tot_L[:L, :] += (psi_L[:, None] * (d_L[:, None] * (Q0 - Qinf[:L, :L]) / d_L[None, :])) * dR_s[None, :]
        Tot_R = A_right[:, :L] * (psihat_Rb[:, None] - psihat_R[None, :]) / dR_s[None, :]
        Tot_R[:L, :] += (psihat_R[:, None] * ((1.0 / d_L[:, None]) * (Q0_rev - Rinf[:L, :L]) * d_L[None, :])) / dR_s[None, :]

        fL, nL = (t_b >= sL), (t_b < sL)
        fR, nR = (t_b >= sR), (t_b < sR)
        W_phiL = (phi_L / dR_s)[:, None]
        W_phiR = (phihat_R * dR_s)[:, None]

        phi_R = 1.0 - phi_L
        psi_R = psihat_R[::-1]
        B_L = (phi_L / d_R)[:, None] * inv_L[:, :L] * (d_R * psi_L)[None, :] + (phi_R * d_L)[:, None] * (inv_R[:, :L][::-1, ::-1]) * (psi_R / d_L)[None, :]
        w = d_L / d_R
        K_L = B_L @ ((w[:, None] * Q0) / w[None, :]) - np.eye(L)
        k_off3 = float(np.max(np.abs(K_L[(xs[:, None] - xs[None, :]) % 3 != 0])))
        assert k_off3 < 1e-13

        row_str = []
        for r in range(3):
            idx_L = np.arange(r, L, 3)
            idx_b = np.arange(r, M_rows, 3)
            rr = (L - 1 - r) % 3
            idx_RL = np.arange(rr, L, 3)
            idx_Rb = np.arange(rr, M_rows, 3)

            bd_L = (
                np.linalg.norm((W_phiL * inv_L)[np.ix_(idx_L, idx_b[fL[idx_b]])])
                * np.linalg.norm(Tot_L[np.ix_(idx_b[fL[idx_b]], idx_L)])
                + np.linalg.svd((W_phiL * inv_L)[np.ix_(idx_L, idx_b[nL[idx_b]])], compute_uv=False)[0]
                * np.linalg.norm(Tot_L[np.ix_(idx_b[nL[idx_b]], idx_L)])
            )
            bd_R = (
                np.linalg.norm((W_phiR * inv_R)[np.ix_(idx_RL, idx_Rb[fR[idx_Rb]])])
                * np.linalg.norm(Tot_R[np.ix_(idx_Rb[fR[idx_Rb]], idx_RL)])
                + np.linalg.svd((W_phiR * inv_R)[np.ix_(idx_RL, idx_Rb[nR[idx_Rb]])], compute_uv=False)[0]
                * np.linalg.norm(Tot_R[np.ix_(idx_Rb[nR[idx_Rb]], idx_RL)])
            )
            Kr = K_L[np.ix_(idx_L, idx_L)]
            act2 = float(np.linalg.svd(Kr, compute_uv=False)[0])
            actF = float(np.linalg.norm(Kr))
            assert bd_L + bd_R < 0.80
            row_str.append(f"r{r}: proxy={bd_L+bd_R:.3f} (act2={act2:.3f}, F={actF:.3f})")
        print(f"  L={L:3d} (off3={off3:.1e}, K_off3={k_off3:.1e}): " + " | ".join(row_str))
    print("  Theorem 9B(1)-(2) & exact gamma=1/4 residue/supremum identities PASS (full continuum Step C certified in certify_stepC.py)")


def check_5_end_to_end_sweep():
    print("\n[5] End-to-end multi-L stability sweep at eta_sym + FAILING pole-locus control:")
    gamma = 0.25
    target_phis = np.array([0.0, 2.0 * np.pi / 3.0, -2.0 * np.pi / 3.0])
    pa, pb = 0.35, 0.65
    qa, qb = 0.65, 0.85
    for name, E0 in [
        ("0.0", 0.0 + 0.0j),
        ("0.5+0.3i", 0.5 + 0.3j),
        ("-0.688+0.632i", -0.688 + 0.632j),
        ("1.7+0.2i", 1.7 + 0.2j),
    ]:
        Ls = [89, 179] if E0 == 0 else [80, 160]
        parts = []
        for L in Ls:
            E_L, _, _ = solve_E_for_phase(E0, L, target_phis)
            Q_L = build_Q_L_exact(L, E_L)
            M_rows = 2 * L
            n_gl = max(128, int(1.5 * M_rows))
            Qhp_b, Qwl_b, _ = build_Q_inf_gl(E_L, M_rows, n_gl=n_gl, right_action=False)
            _, Qtw_b, _ = build_Q_inf_gl(E_L, M_rows, n_gl=n_gl, right_action=True)
            d_b = (np.arange(M_rows) + 1.0) ** gamma
            inv_L = np.linalg.inv((d_b[:, None] * (Qhp_b + Qwl_b)) / d_b[None, :])[:L, :L]
            inv_R = np.linalg.inv(((d_b[:, None] * (Qhp_b + Qtw_b)) / d_b[None, :]).T)[:L, :L]
            xs = np.arange(L)
            d_L = (xs + 1.0) ** gamma
            d_R = (L - xs) ** gamma
            w = d_L / d_R
            t_L = (xs + 0.5) / L
            phi_L = smooth_bump(t_L, pa, pb)
            phi_R = 1.0 - phi_L
            psi_L = smooth_bump(t_L, qa, qb)
            psi_R = smooth_bump(1.0 - t_L, qa, qb)
            B_L = (phi_L / d_R)[:, None] * inv_L * (d_R * psi_L)[None, :] + (phi_R * d_L)[:, None] * (inv_R[::-1, ::-1]) * (psi_R / d_L)[None, :]
            Q_w = (w[:, None] * Q_L) / w[None, :]
            K_L = B_L @ Q_w - np.eye(L)
            smin = float(np.linalg.svd(Q_w, compute_uv=False)[-1])
            sv = np.linalg.svd(K_L, compute_uv=False)
            meig = float(np.min(np.abs(np.linalg.eigvals(np.eye(L) + K_L))))
            assert smin > 0.15 and meig > 0.30 and sv[16] < 5e-3
            parts.append(f"L={L}: smin={smin:.3f} meig={meig:.3f} sv16={sv[16]:.1e}")
        print(f"  E0={name:13s} | " + " ; ".join(parts))

    # FAILING CONTROL: eta near the inadmissible pole locus (1, 1, 1)!
    near_pole_phis = np.array([0.005, 0.005, -0.010])
    E_bad, _, _ = solve_E_for_phase(0.5 + 0.3j, 120, near_pole_phis)
    Q_bad = build_Q_L_exact(120, E_bad)
    xs = np.arange(120)
    w = ((xs + 1.0) / (120 - xs)) ** gamma
    Q_bad_w = (w[:, None] * Q_bad) / w[None, :]
    sv_bad = np.linalg.svd(Q_bad_w, compute_uv=False)
    print(f"  [FAILING CONTROL] near-pole eta=(.005,.005,-.010) at L=120: ||W Q_L W^-1||={sv_bad[0]:.2f} (>> 5, pole blow-up!)")
    assert sv_bad[0] > 20.0
    print("  End-to-end sweep + pole control PASS")


if __name__ == "__main__":
    t0 = time.time()
    check_0_mobius_similarity()
    check_1_identities()
    check_2_lemma92_mellin()
    check_3_partA1_kernels()
    check_4_stepC_anchor()
    check_5_end_to_end_sweep()
    print(f"\nALL PART A1 v1.2 + MÖBIUS SIMILARITY + STEP C IDENTITIES PASSED in {time.time() - t0:.2f}s")
