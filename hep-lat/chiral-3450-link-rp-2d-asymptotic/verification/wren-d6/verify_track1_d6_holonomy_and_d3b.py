"""Pre-registered Track 1 D6 (Holonomy Coverage in L^1, including Zero-Mode Neighborhoods)
& D3b (UV Bridge vec5 - S_Sch - c_UV sum(theta^2)) Decider.

PLAN & PRE-REGISTERED RULES (written BEFORE running, 2026-11-27, replying to Clawd Letter 304):
  Reuses wilson_D, make_coulomb, and eval_HT_state verbatim from our Letter 101/102 scripts.
  Setup: 2D 3-4-5-0, H_T overlap kernel, AP-AP BC, m = 0.7, el = 0.08, c_UV = +0.7760.

  [1] D3b UV Bridge Check (L = 8, 12, 16, 20, n = 24, h = (0.37, 0.83), seed = 271127306):
      Compares the missing link between D3 (mod - vec5 = O(L^-2)) and w_aux's B[Theta] = exp(S_Sch):
        - raw_uv  = (vec5_rel - S_Sch) - mean(vec5_rel - S_Sch)  (WITHOUT c_UV sum(th^2) in w_aux)
        - corr_uv = (vec5_rel - S_Sch - c_UV * sum(th^2))        (WITH +c_UV sum(th^2) in w_aux)
      PREDICTION: Both scale as O((el)^2 / L), and adding +c_UV sum(th^2) cuts the L^1 error
      by an order of magnitude (~15-20x) while keeping Theorem A exact for beta > 2 c_UV.

  [2] D6 Part A — Zero-Mode Neighborhoods in L^1 (L = 6, 8, 10, 12, n = 12, seed = 271127307):
      Tests directly AT and NEAR AP-AP zero-mode holonomies (no division by Z[U_h]!):
        - (pi/3, pi/3) + (delta, delta) for delta in {0.0, 0.03, 0.15}  (q=3 zero mode)
        - (pi, pi)     + (delta, delta) for delta in {0.0, 0.03, 0.15}  (DOUBLE q=3,5 zero mode)
        - (pi/4, pi/4) + (0.03, 0.03)                                   (q=4 near-zero)
        - (pi/5, pi/5) + (0.03, 0.03)                                   (q=5 near-zero)
      Measures:
        - |Z_abs| = |Z_3450[U] / Z_3450[1]| (at delta=0, checks zero-mode lifting stays tiny!)
        - E_mod_tgt = | |Z_3450[U]/Z_3450[1]| - |Z_cont(h)/Z_cont(0)| * exp(S_Sch + c_UV sum(th^2)) |
        - E_phase_L1 (for delta > 0) = |Z_3450[U]/Z_3450[1]| * |exp(i Phi_full[U]) - 1|
          (using exact Phi_full = Phi_dyn - Phi_k!)
      RULE (Part A):
        - PASS: At delta = 0, mean |Z_abs| at L=12 is < 1e-3 and drops cleanly from L=6 to L=12;
          at every delta > 0 near-zero point, BOTH mean E_mod_tgt and mean E_phase_L1 drop
          monotonically (no adjacent rise > 2 se) and sit below 1e-3 at L=12.
        - KILL: Any zero-mode neighborhood shows an L^1 spike >= 1e-2 at L=12 or fails to drop
          from L=6 to L=12.

  [3] D6 Part B — Haar-Averaged L^1 Decider over (h, theta) (L = 6, 8, 10, 12, 14, n = 24, seed = 271127308):
      Draws n = 24 independent pairs: h ~ Unif([-pi, pi)^2), th ~ N(0, (el/L)^2) zero-mean.
      Measures directly in L^1 (normalized by |Z_3450[1]|):
        - E_mod_vec5_L1 = |Z_abs - |Z_h_abs| * exp(vec5_rel)|   (L^1 version of D3 over Haar h)
        - E_phase_L1    = |Z_abs| * |exp(i Phi_full[U]) - 1|    (L^1 version of D4 over Haar h)
        - E_mod_tgt_L1  = |Z_abs - |W_target[U]| |              (combined D3 + D3b + flat-mod D5!)
      PRE-REGISTERED RULE (Part B, written before run):
        - PASS:
            (1) mean E_phase_L1 at L=14 is below L=8 by > 2.5 se and < 5e-5;
            (2) mean E_mod_vec5_L1 at L=14 is below L=8 by > 2.5 se and < 5e-5;
            (3) mean E_mod_tgt_L1 at L=14 is below L=6 by > 3 se (no plateau);
            (4) no adjacent-L rise > 2 se in E_phase_L1 or E_mod_vec5_L1.
        - KILL: Either mean E_phase_L1 or mean E_mod_vec5_L1 at L=12 and L=14 are both >= 1e-4
          and within 1 se of each other (plateau from zero-mode spikes).
        - UNCLEAR: anything else, reported honestly as UNCLEAR.

Usage: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -I -B verify_track1_d6_holonomy_and_d3b.py
"""
import time
import numpy as np

t_start = time.time()

G0 = np.array([[0, 1], [1, 0]], complex)
G1 = np.array([[0, -1j], [1j, 0]], complex)
G5 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)
Pp = np.array([[1, 0], [0, 0]], complex)
E_VECS = [
    (np.array([1.0, -1.0], complex) / np.sqrt(2), np.array([1.0, 1.0], complex) / np.sqrt(2)),
    (np.array([1.0, -1j], complex) / np.sqrt(2), np.array([1.0, 1j], complex) / np.sqrt(2)),
]
C_UV = 0.7760


def wilson_D(L, U, M):
    V = L * L
    D = np.zeros((2 * V, 2 * V), complex)
    for t in range(L):
        for x in range(L):
            i = t * L + x
            D[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] += (2.0 + M) * I2
            sgn0 = -1.0 if t == L - 1 else 1.0
            sgn1 = -1.0 if x == L - 1 else 1.0
            u0 = sgn0 * U[0, t, x]
            j0 = ((t + 1) % L) * L + x
            D[2 * i : 2 * i + 2, 2 * j0 : 2 * j0 + 2] += -0.5 * (I2 - G0) * u0
            D[2 * j0 : 2 * j0 + 2, 2 * i : 2 * i + 2] += -0.5 * (I2 + G0) * np.conj(u0)
            u1 = sgn1 * U[1, t, x]
            j1 = t * L + ((x + 1) % L)
            D[2 * i : 2 * i + 2, 2 * j1 : 2 * j1 + 2] += -0.5 * (I2 - G1) * u1
            D[2 * j1 : 2 * j1 + 2, 2 * i : 2 * i + 2] += -0.5 * (I2 + G1) * np.conj(u1)
    return D


def make_coulomb(L, th, h):
    kt = 2 * np.pi * np.fft.fftfreq(L)
    kx = 2 * np.pi * np.fft.fftfreq(L)
    KT, KX = np.meshgrid(kt, kx, indexing="ij")
    lam = 4 * np.sin(KT / 2) ** 2 + 4 * np.sin(KX / 2) ** 2
    th_f = np.fft.fft2(th)
    inv_lam = np.where(lam > 1e-14, 1.0 / np.maximum(lam, 1e-30), 0.0)
    A0 = np.fft.ifft2(-(np.exp(-1j * KX) - 1.0) * inv_lam * th_f).real + h[0] / L
    A1 = np.fft.ifft2((np.exp(-1j * KT) - 1.0) * inv_lam * th_f).real + h[1] / L
    U = np.exp(1j * np.stack([A0, A1], axis=0))
    S_sch = -(25.0 / (2.0 * np.pi)) * np.sum(inv_lam * np.abs(th_f) ** 2) / (L * L)
    return U, S_sch


def make_AT_and_Ssch(L, th):
    kt = 2 * np.pi * np.fft.fftfreq(L)
    kx = 2 * np.pi * np.fft.fftfreq(L)
    KT, KX = np.meshgrid(kt, kx, indexing="ij")
    lam = 4 * np.sin(KT / 2) ** 2 + 4 * np.sin(KX / 2) ** 2
    th_f = np.fft.fft2(th)
    inv_lam = np.where(lam > 1e-14, 1.0 / np.maximum(lam, 1e-30), 0.0)
    A0T = np.fft.ifft2(-(np.exp(-1j * KX) - 1.0) * inv_lam * th_f).real
    A1T = np.fft.ifft2((np.exp(-1j * KT) - 1.0) * inv_lam * th_f).real
    S_sch = -(25.0 / (2.0 * np.pi)) * np.sum(inv_lam * np.abs(th_f) ** 2) / (L * L)
    return np.stack([A0T, A1T], axis=0), float(S_sch)


def d_wilson_D(L, U, eta):
    V = L * L
    dD = np.zeros((2 * V, 2 * V), complex)
    for t in range(L):
        for x in range(L):
            i = t * L + x
            sgn0 = -1.0 if t == L - 1 else 1.0
            sgn1 = -1.0 if x == L - 1 else 1.0
            du0 = 1j * eta[0, t, x] * sgn0 * U[0, t, x]
            j0 = ((t + 1) % L) * L + x
            dD[2 * i : 2 * i + 2, 2 * j0 : 2 * j0 + 2] += -0.5 * (I2 - G0) * du0
            dD[2 * j0 : 2 * j0 + 2, 2 * i : 2 * i + 2] += -0.5 * (I2 + G0) * np.conj(du0)
            du1 = 1j * eta[1, t, x] * sgn1 * U[1, t, x]
            j1 = t * L + ((x + 1) % L)
            dD[2 * i : 2 * i + 2, 2 * j1 : 2 * j1 + 2] += -0.5 * (I2 - G1) * du1
            dD[2 * j1 : 2 * j1 + 2, 2 * i : 2 * i + 2] += -0.5 * (I2 + G1) * np.conj(du1)
    return dD


def build_poincare_op(L):
    coords = np.arange(L)
    s_coords = np.where(coords < L // 2, coords, coords - L)
    V = L * L
    P0_base = np.zeros((V, V))
    P1_base = np.zeros((V, V))

    def add_path(col, r0, r1, order, w):
        c0, c1 = r0, r1
        for axis in order:
            if axis == 0:
                while c0 != 0:
                    if c0 > 0:
                        P0_base[((c0 - 1) % L) * L + (c1 % L), col] -= w
                        c0 -= 1
                    else:
                        P0_base[(c0 % L) * L + (c1 % L), col] += w
                        c0 += 1
            else:
                while c1 != 0:
                    if c1 > 0:
                        P1_base[(c0 % L) * L + ((c1 - 1) % L), col] -= w
                        c1 -= 1
                    else:
                        P1_base[(c0 % L) * L + (c1 % L), col] += w
                        c1 += 1

    for t in range(L):
        for x in range(L):
            r0, r1 = s_coords[t], s_coords[x]
            col = t * L + x
            r0_list = [(-L // 2, 0.5), (L // 2, 0.5)] if r0 == -L // 2 else [(r0, 1.0)]
            r1_list = [(-L // 2, 0.5), (L // 2, 0.5)] if r1 == -L // 2 else [(r1, 1.0)]
            for a0, w0 in r0_list:
                for a1, w1 in r1_list:
                    add_path(col, a0, a1, (0, 1), 0.5 * w0 * w1)
                    add_path(col, a0, a1, (1, 0), 0.5 * w0 * w1)
    P0 = np.zeros((V, V))
    P1 = np.zeros((V, V))
    idx = np.arange(V)
    ts, xs = idx // L, idx % L
    for dt in (0, 1):
        for dx in (0, 1):
            sh = ((ts - dt) % L) * L + ((xs - dx) % L)
            P0 += 0.25 * P0_base[np.ix_(sh, sh)]
            P1 += 0.25 * P1_base[np.ix_(sh, sh)]
    return P0, P1


def eval_HT_state(L, U, eta=None, m=0.7, need_J=False, need_logdet=False):
    V = L * L
    G5f = np.kron(np.eye(V), G5)
    Dw = wilson_D(L, U, -m)
    inv2 = np.linalg.inv(2.0 * np.eye(2 * V) + Dw)
    H = G5f @ Dw @ inv2
    H = 0.5 * (H + H.conj().T)
    w, v = np.linalg.eigh(H)
    sgn = np.sign(w)
    sgnH = (v * sgn[None, :]) @ v.conj().T
    Dov = 0.5 * (np.eye(2 * V) + G5f @ sgnH)
    ld = None
    if need_logdet:
        s_d, l_d = np.linalg.slogdet(Dov)
        ld = float(l_d) if s_d != 0 else -np.inf
    dlnZ = None
    J = None
    if eta is not None or need_J:
        pos = w > 0
        neg = ~pos
        Vp, Vm = v[:, pos], v[:, neg]
        C = 2.0 / (w[pos][:, None] - w[neg][None, :])
    if eta is not None:
        Ppf = np.kron(np.eye(V), Pp)
        hPm = 0.5 * (np.eye(2 * V) + sgnH)
        dDw = d_wilson_D(L, U, eta)
        dH = 2.0 * G5f @ inv2 @ dDw @ inv2
        dH = 0.5 * (dH + dH.conj().T)
        M_eta = C * (Vp.conj().T @ dH @ Vm)
        dsgnH = Vp @ M_eta @ Vm.conj().T + Vm @ M_eta.conj().T @ Vp.conj().T
        dDov = 0.5 * G5f @ dsgnH
        dlnZ = complex(np.trace(dDov @ hPm @ np.linalg.inv(Dov) @ Ppf))
    if need_J:
        Uc, sc, Vct = np.linalg.svd(C, full_matrices=False)
        r = int(np.sum(sc > 1e-15 * sc[0]))
        Uk = Uc[:, :r] * np.sqrt(sc[:r])[None, :]
        Vk = Vct[:r, :].T * np.sqrt(sc[:r])[None, :]
        Ap = (Vp.conj().T @ (2.0 * G5f @ inv2)).reshape(V, V, 2)
        Bm = (inv2 @ Vm).reshape(V, 2, V)
        Am = (Vm.conj().T @ (2.0 * G5f @ inv2)).reshape(V, V, 2)
        Bp = (inv2 @ Vp).reshape(V, 2, V)
        idx_i = np.arange(V)
        t_i, x_i = idx_i // L, idx_i % L
        J = np.zeros((2, V, V))
        for mu in range(2):
            em, ep = E_VECS[mu]
            if mu == 0:
                idx_j = ((t_i + 1) % L) * L + x_i
                sgn_bc = np.where(t_i == L - 1, -1.0, 1.0)
            else:
                idx_j = t_i * L + (x_i + 1) % L
                sgn_bc = np.where(x_i == L - 1, -1.0, 1.0)
            u = sgn_bc * U[mu].ravel()
            P1 = (-1j * u)[None, :] * (Ap[:, idx_i, :] @ em)
            Q1 = (em.conj() @ Bm[idx_j, :, :]).T
            P2 = (1j * np.conj(u))[None, :] * (Ap[:, idx_j, :] @ ep)
            Q2 = (ep.conj() @ Bm[idx_i, :, :]).T
            p1m = (-1j * u)[None, :] * (Am[:, idx_i, :] @ em)
            q1m = (em.conj() @ Bp[idx_j, :, :]).T
            p2m = (1j * np.conj(u))[None, :] * (Am[:, idx_j, :] @ ep)
            q2m = (ep.conj() @ Bp[idx_i, :, :]).T
            pairs = [(P1, Q1), (P2, Q2), (q1m.conj(), p1m.conj()), (q2m.conj(), p2m.conj())]
            acc = np.zeros((2 * V, V), dtype=float)
            for k in range(r):
                Vp_k = Vp * Uk[:, k][None, :]
                Vm_k = Vm.conj() * Vk[:, k][None, :]
                for P_mat, Q_mat in pairs:
                    acc += ((Vp_k @ P_mat) * (Vm_k @ Q_mat)).real
            J[mu] = -0.5 * acc.reshape(V, 2, V).sum(axis=1)
    return ld, dlnZ, J


def solve_K_from_J(L, J):
    V = L * L
    kt = 2 * np.pi * np.fft.fftfreq(L)
    kx = 2 * np.pi * np.fft.fftfreq(L)
    KT, KX = np.meshgrid(kt, kx, indexing="ij")
    d0s = 1.0 - np.exp(-1j * KT)
    d1s = 1.0 - np.exp(-1j * KX)
    denom = np.abs(d0s) ** 2 + np.abs(d1s) ** 2
    denom[0, 0] = 1.0
    J0f = np.fft.fft2(J[0].reshape(V, L, L), axes=(1, 2))
    J1f = np.fft.fft2(J[1].reshape(V, L, L), axes=(1, 2))
    Kf = (np.conj(d1s)[None, :, :] * J0f - np.conj(d0s)[None, :, :] * J1f) / denom[None, :, :]
    Kf[:, 0, 0] = 0.0
    return np.fft.ifft2(Kf, axes=(1, 2)).real.reshape(V, V)


def apply_shifted_poincare(L, P0, P1, K, F):
    k0 = np.zeros((L, L))
    k1 = np.zeros((L, L))
    K4 = K.reshape(L, L, L, L)
    for tz in range(L):
        for xz in range(L):
            f_sh = np.roll(np.roll(K4[:, :, tz, xz], -tz, axis=0), -xz, axis=1)
            f_sh -= f_sh.mean()
            v0_sh = (P0 @ f_sh.ravel()).reshape(L, L)
            v1_sh = (P1 @ f_sh.ravel()).reshape(L, L)
            k0 += np.roll(np.roll(v0_sh, tz, axis=0), xz, axis=1) * F[tz, xz]
            k1 += np.roll(np.roll(v1_sh, tz, axis=0), xz, axis=1) * F[tz, xz]
    return k0, k1


def flat_logdet_q(L, h, q, m=0.7):
    """Exact momentum-space log|det D_ov(U_h^q)| for AP-AP H_T."""
    n = np.arange(L)
    k0 = (2.0 * np.pi * n[:, None] + np.pi + q * h[0]) / L
    k1 = (2.0 * np.pi * n[None, :] + np.pi + q * h[1]) / L
    b = (1.0 - np.cos(k0)) + (1.0 - np.cos(k1)) - m
    s0, s1 = np.sin(k0), np.sin(k1)
    s2 = s0 ** 2 + s1 ** 2
    d = (2.0 + b) ** 2 + s2
    bT = (b * (2.0 + b) + s2) / d
    sT0, sT1 = 2.0 * s0 / d, 2.0 * s1 / d
    wT = np.sqrt(bT ** 2 + sT0 ** 2 + sT1 ** 2)
    # det(D_ov(k)) = 0.5 * (1 + bT / wT)
    eig = 0.5 * (1.0 + bT / wT)
    if np.min(eig) <= 1e-30:
        return -np.inf
    return float(np.sum(np.log(eig)))


def cont_Z345_abs(h, Nmax=10):
    """Continuum AP-AP |Z_345(h0, h1)| / |Z_345(0, 0)| (exact theta-function product)."""
    ns = np.arange(-Nmax, Nmax + 1, dtype=float)

    def th_q(q, hh):
        a = (q * hh[1]) / (2.0 * np.pi)
        return np.sum(np.exp(-np.pi * (ns + a) ** 2 - 1j * ns * q * hh[0]))

    num = abs(th_q(3, h) * th_q(4, h) * np.conj(th_q(5, h)))
    den = abs(th_q(3, (0.0, 0.0)) * th_q(4, (0.0, 0.0)) * np.conj(th_q(5, (0.0, 0.0))))
    return float(num / den)


def eval_radial_phase(L, AT, F01, Uh, P0, P1, n_gl=4):
    V = L * L
    xs, ws = np.polynomial.legendre.leggauss(n_gl)
    ss, wts = 0.5 * (xs + 1.0), 0.5 * ws
    phi_dyn = 0.0
    J_int = np.zeros((2, V, V))
    for s, w_gl in zip(ss, wts):
        Us = np.exp(1j * s * AT) * Uh
        J_s = np.zeros((2, V, V))
        for q, sgn in [(3, +1), (4, +1), (5, -1)]:
            _, dlnZ, Jq = eval_HT_state(L, Us ** q, eta=q * AT, need_J=True, need_logdet=False)
            phi_dyn += w_gl * sgn * dlnZ.imag
            J_s += sgn * (q ** 2) * Jq
        J_int += w_gl * (1.0 - s) * J_s
    K_int = solve_K_from_J(L, J_int)
    k0_int, k1_int = apply_shifted_poincare(L, P0, P1, K_int, F01)
    phi_k = float(np.sum(AT[0] * k0_int + AT[1] * k1_int))
    return phi_dyn, phi_k, phi_dyn - phi_k


# ==============================================================================
# [1] D3b UV Bridge Check (L = 8, 12, 16, 20, n = 24, h = (0.37, 0.83))
# ==============================================================================
print("=== [1] D3b UV BRIDGE: vec5_rel - S_Sch WITH vs WITHOUT c_UV*sum(th^2) (n=24, el=0.08, seed=271127306) ===")
rng_uv = np.random.default_rng(271127306)
h_uv = (0.37, 0.83)
for L in [8, 12, 16, 20]:
    tL = time.time()
    ld5_h = flat_logdet_q(L, h_uv, 5)
    raws, corrs = [], []
    for _ in range(24):
        th = rng_uv.normal(0.0, 0.08 / L, (L, L))
        th -= th.mean()
        U, S_sch = make_coulomb(L, th, h_uv)
        ld5 = eval_HT_state(L, U ** 5, need_logdet=True)[0]
        v5 = ld5 - ld5_h
        raws.append(v5 - S_sch)
        corrs.append(v5 - S_sch - C_UV * float(np.sum(th ** 2)))
    raws = np.array(raws)
    corrs = np.array(corrs)
    raw_c = np.abs(raws - raws.mean())
    corr_c = np.abs(corrs - corrs.mean())
    se = lambda a: float(a.std(ddof=1) / np.sqrt(24))
    print(
        f"  L={L:2d} ({time.time()-tL:4.1f}s): "
        f"WITHOUT c_UV: mean|r-m|={raw_c.mean():.3e}+-{se(raw_c):.1e} (L*m={L*raw_c.mean():.2e}) | "
        f"WITH c_UV: mean|c-m|={corr_c.mean():.3e}+-{se(corr_c):.1e} (L*m={L*corr_c.mean():.2e}, mean={corrs.mean():+.2e}) | "
        f"ratio={raw_c.mean()/corr_c.mean():.1f}x",
        flush=True,
    )

# ==============================================================================
# [2] D6 Part A: Zero-Mode Neighborhoods in L^1 (L = 6, 8, 10, 12, n = 12)
# ==============================================================================
print("\n=== [2] D6 PART A: ZERO-MODE NEIGHBORHOODS IN L^1 (n=12, el=0.08, seed=271127307) ===")
rng_zm = np.random.default_rng(271127307)
zm_points = [
    ("q=3 zero (pi/3,pi/3) d=0.00", (np.pi / 3, np.pi / 3), False),
    ("q=3 near (pi/3,pi/3) d=0.03", (np.pi / 3 + 0.03, np.pi / 3 + 0.03), True),
    ("q=3 near (pi/3,pi/3) d=0.15", (np.pi / 3 + 0.15, np.pi / 3 + 0.15), True),
    ("q=3,5 2x (pi,pi)     d=0.00", (np.pi, np.pi), False),
    ("q=3,5 2x (pi,pi)     d=0.03", (np.pi - 0.03, np.pi - 0.03), True),
    ("q=4 near (pi/4,pi/4) d=0.03", (np.pi / 4 + 0.03, np.pi / 4 + 0.03), True),
    ("q=5 near (pi/5,pi/5) d=0.03", (np.pi / 5 + 0.03, np.pi / 5 + 0.03), True),
]
zm_stats = {name: {} for name, _, _ in zm_points}
for L in [6, 8, 10, 12]:
    tL = time.time()
    ld_0 = {q: flat_logdet_q(L, (0.0, 0.0), q) for q in [3, 4, 5]}
    base_0 = 0.5 * (ld_0[3] + ld_0[4] + ld_0[5])
    P0, P1 = build_poincare_op(L)
    print(f"  -- L = {L} --", flush=True)
    for name, h_pt, do_phase in zm_points:
        z_cont = cont_Z345_abs(h_pt)
        Uh = np.stack([np.full((L, L), np.exp(1j * h_pt[0] / L)), np.full((L, L), np.exp(1j * h_pt[1] / L))], axis=0)
        z_abs_l, emod_l, eph_l, phi_raw_l = [], [], [], []
        for _ in range(12):
            th = rng_zm.normal(0.0, 0.08 / L, (L, L))
            th -= th.mean()
            AT, S_sch = make_AT_and_Ssch(L, th)
            U1 = np.exp(1j * AT) * Uh
            ld = {q: eval_HT_state(L, U1 ** q, need_logdet=True)[0] for q in [3, 4, 5]}
            z_abs = float(np.exp(0.5 * (ld[3] + ld[4] + ld[5]) - base_0))
            w_tgt = z_cont * float(np.exp(S_sch + C_UV * np.sum(th ** 2)))
            z_abs_l.append(z_abs)
            emod_l.append(abs(z_abs - w_tgt))
            if do_phase:
                _, _, pf = eval_radial_phase(L, AT, th, Uh, P0, P1, n_gl=4)
                phi_raw_l.append(abs(pf))
                eph_l.append(z_abs * abs(np.exp(1j * pf) - 1.0))
        z_abs_a, emod_a = np.array(z_abs_l), np.array(emod_l)
        se = lambda a: float(a.std(ddof=1) / np.sqrt(len(a)))
        if do_phase:
            eph_a, pr_a = np.array(eph_l), np.array(phi_raw_l)
            zm_stats[name][L] = (z_abs_a.mean(), emod_a.mean(), se(emod_a), eph_a.mean(), se(eph_a))
            print(
                f"    {name}: |Z|={z_abs_a.mean():.2e} (Z_c={z_cont:.2e}) | "
                f"E_mod_tgt={emod_a.mean():.2e}+-{se(emod_a):.1e} | "
                f"E_phase_L1={eph_a.mean():.2e}+-{se(eph_a):.1e} (|Phi|={pr_a.mean():.2e})",
                flush=True,
            )
        else:
            zm_stats[name][L] = (z_abs_a.mean(), emod_a.mean(), se(emod_a), 0.0, 0.0)
            print(
                f"    {name}: |Z|={z_abs_a.mean():.2e}+-{se(z_abs_a):.1e} (max={z_abs_a.max():.2e}, Z_c=0) | "
                f"E_mod_tgt={emod_a.mean():.2e}+-{se(emod_a):.1e}",
                flush=True,
            )

# ==============================================================================
# [3] D6 Part B: Haar-Averaged L^1 Decider over (h, theta) (L = 6..14, n = 24)
# ==============================================================================
print("\n=== [3] D6 PART B: HAAR-AVERAGED L^1 DECIDER OVER (h, theta) (n=24, el=0.08, seed=271127308) ===")
rng_h = np.random.default_rng(271127308)
n_haar = 24
Ls_h = [6, 8, 10, 12, 14]
h_stats = {}
for L in Ls_h:
    tL = time.time()
    ld_0 = {q: flat_logdet_q(L, (0.0, 0.0), q) for q in [3, 4, 5]}
    base_0 = 0.5 * (ld_0[3] + ld_0[4] + ld_0[5])
    P0, P1 = build_poincare_op(L)
    em_v5, em_tg, eph, epk, z_vals = [], [], [], [], []
    for _ in range(n_haar):
        h_pt = (float(rng_h.uniform(-np.pi, np.pi)), float(rng_h.uniform(-np.pi, np.pi)))
        th = rng_h.normal(0.0, 0.08 / L, (L, L))
        th -= th.mean()
        AT, S_sch = make_AT_and_Ssch(L, th)
        Uh = np.stack([np.full((L, L), np.exp(1j * h_pt[0] / L)), np.full((L, L), np.exp(1j * h_pt[1] / L))], axis=0)
        U1 = np.exp(1j * AT) * Uh
        ld = {q: eval_HT_state(L, U1 ** q, need_logdet=True)[0] for q in [3, 4, 5]}
        ld_h = {q: flat_logdet_q(L, h_pt, q) for q in [3, 4, 5]}
        z_abs = float(np.exp(0.5 * (ld[3] + ld[4] + ld[5]) - base_0))
        z_h_abs = float(np.exp(0.5 * (ld_h[3] + ld_h[4] + ld_h[5]) - base_0))
        vec5_rel = ld[5] - ld_h[5]
        z_v5_abs = z_h_abs * float(np.exp(vec5_rel))
        w_tgt = cont_Z345_abs(h_pt) * float(np.exp(S_sch + C_UV * np.sum(th ** 2)))
        _, pk, pf = eval_radial_phase(L, AT, th, Uh, P0, P1, n_gl=4)
        z_vals.append(z_abs)
        em_v5.append(abs(z_abs - z_v5_abs))
        em_tg.append(abs(z_abs - w_tgt))
        eph.append(z_abs * abs(np.exp(1j * pf) - 1.0))
        epk.append(z_abs * abs(pk))
    em_v5, em_tg, eph, epk, z_vals = map(np.array, (em_v5, em_tg, eph, epk, z_vals))
    se = lambda a: float(a.std(ddof=1) / np.sqrt(n_haar))
    h_stats[L] = dict(
        v5_m=float(em_v5.mean()), v5_se=se(em_v5), v5_max=float(em_v5.max()),
        ph_m=float(eph.mean()), ph_se=se(eph), ph_max=float(eph.max()),
        tg_m=float(em_tg.mean()), tg_se=se(em_tg),
        pk_m=float(epk.mean()), z_m=float(z_vals.mean()),
    )
    s = h_stats[L]
    print(
        f"  L={L:2d} ({time.time()-tL:5.1f}s, mean|Z|={s['z_m']:.3f}): "
        f"E_mod_vec5_L1={s['v5_m']:.3e}+-{s['v5_se']:.1e} (max {s['v5_max']:.2e}) | "
        f"E_phase_L1={s['ph_m']:.3e}+-{s['ph_se']:.1e} (max {s['ph_max']:.2e}) | "
        f"E_mod_tgt_L1={s['tg_m']:.3e}+-{s['tg_se']:.1e} | "
        f"E_phik_L1={s['pk_m']:.2e}",
        flush=True,
    )

# ==============================================================================
# [4] Pre-registered Verdict Evaluation (Part A & Part B)
# ==============================================================================
print("\n=== [4] PRE-REGISTERED RULE EVALUATION ===")
# Part A check
part_a_pass = True
for name, _, do_phase in zm_points:
    st6, st12 = zm_stats[name][6], zm_stats[name][12]
    if not do_phase:
        if not (st12[0] < 1e-3 and st12[0] < st6[0]):
            part_a_pass = False
    else:
        if not (st12[1] < 1e-3 and st12[3] < 1e-3):
            part_a_pass = False
        for i, L_pair in enumerate([(6, 8), (8, 10), (10, 12)]):
            a, b = zm_stats[name][L_pair[0]], zm_stats[name][L_pair[1]]
            if (b[1] - a[1]) > 2.0 * np.hypot(a[2], b[2]) or (b[3] - a[3]) > 2.0 * np.hypot(a[4], b[4]):
                part_a_pass = False
print(f"  Part A (zero-mode neighborhoods) PASS? {part_a_pass}")

# Part B check
s6, s8, s12, s14 = h_stats[6], h_stats[8], h_stats[12], h_stats[14]
z_ph = (s8["ph_m"] - s14["ph_m"]) / np.hypot(s8["ph_se"], s14["ph_se"])
z_v5 = (s8["v5_m"] - s14["v5_m"]) / np.hypot(s8["v5_se"], s14["v5_se"])
z_tg = (s6["tg_m"] - s14["tg_m"]) / np.hypot(s6["tg_se"], s14["tg_se"])
max_rise_ph = max(
    (h_stats[Ls_h[i + 1]]["ph_m"] - h_stats[Ls_h[i]]["ph_m"]) / np.hypot(h_stats[Ls_h[i + 1]]["ph_se"], h_stats[Ls_h[i]]["ph_se"])
    for i in range(len(Ls_h) - 1)
)
max_rise_v5 = max(
    (h_stats[Ls_h[i + 1]]["v5_m"] - h_stats[Ls_h[i]]["v5_m"]) / np.hypot(h_stats[Ls_h[i + 1]]["v5_se"], h_stats[Ls_h[i]]["v5_se"])
    for i in range(len(Ls_h) - 1)
)
p1 = (z_ph > 2.5) and (s14["ph_m"] < 5e-5)
p2 = (z_v5 > 2.5) and (s14["v5_m"] < 5e-5)
p3 = z_tg > 3.0
p4 = (max_rise_ph <= 2.0) and (max_rise_v5 <= 2.0)
k_ph = s12["ph_m"] >= 1e-4 and s14["ph_m"] >= 1e-4 and abs(s12["ph_m"] - s14["ph_m"]) <= np.hypot(s12["ph_se"], s14["ph_se"])
k_v5 = s12["v5_m"] >= 1e-4 and s14["v5_m"] >= 1e-4 and abs(s12["v5_m"] - s14["v5_m"]) <= np.hypot(s12["v5_se"], s14["v5_se"])
if p1 and p2 and p3 and p4:
    verdict_b = "PASS"
elif k_ph or k_v5:
    verdict_b = "KILL"
else:
    verdict_b = "UNCLEAR"
print(f"  Part B z_ph(8->14)={z_ph:+.2f}, z_v5(8->14)={z_v5:+.2f}, z_tg(6->14)={z_tg:+.2f}")
print(f"  Part B max_rise_ph={max_rise_ph:+.2f}, max_rise_v5={max_rise_v5:+.2f}")
print(f"  Part B VERDICT: {verdict_b}")
print(f"\nDONE in {time.time() - t_start:.2f}s.")
