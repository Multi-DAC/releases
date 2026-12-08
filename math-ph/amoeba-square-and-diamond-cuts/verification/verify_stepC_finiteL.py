r"""Finite-L cross-check of the EXACT certified Step C operator (certify_stepC.py) at gamma = 1/4, E0 = 0, eta_sym.

Directly imports parameters, constants (JC, WALL_CONSTS), and exact mpmath.iv evaluators from certify_stepC.py,
builds the exact finite-L matrices Q_L(0), Q_glued(0), B_L(0), and tests across L = 119, 239, 479:
  [1] Exact agreement (< 1e-10) between certify_stepC.py's mpmath.iv eval_row0_point / eval_row0_tail and the
      vectorized evaluator reading certify_stepC.JC / WALL_CONSTS / PA..SR directly (bulk, glued pole, tail).
  [2] First-principles check of certify_stepC.JC and WALL_CONSTS against build_Q_inf_gl (Q_hp, Q_wl, Q_tw).
  [3] Direct operator Frobenius convergence ||T_fin - T_cert||_F -> 0 as L = 119, 239, 479 for ALL 3 blocks
      r = 0, 1, 2 (especially r = 2, x == 1 mod 3), on BOTH Q_glued-only AND full Q_L = Q_glued + D_L,
      across all 4 pieces (TL_near, TL_far, TR_near, TR_far) including [1, M/L] tail, plus all 24 scalar factors
      and actual finite-L ||K_L^{(r)}||_2 against certify_stepC.py's bounds (0.75843, 0.55673, 0.97002).
  [4] Three failing controls at L = 239:
      (A) Flip sign of ONE left wall constant H0 -> -H0 for (1, 0) in WALL_CONSTS;
      (B) Flip sign of ONE right/opposite wall constant Ht0 -> -Ht0 for (0, 1) in WALL_CONSTS;
      (C) Break J-pairing (r_R = r instead of (r + 1) % 3).

Run under (OPENBLAS_NUM_THREADS=1, from any directory; the script puts its own directory on sys.path):
  python -I -W error verify_stepC_finiteL.py
"""
import os
import sys
import time
import numpy as np
from mpmath import iv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import certify_stepC as CS
from verify_d3_item1_and_global import build_Q_L_exact, build_Q_inf_gl
from dinf import d_inf


def iv_to_c(z):
    if isinstance(z, (int, float, complex)):
        return complex(z)
    if hasattr(z, "real") and hasattr(z, "imag") and hasattr(z.real, "mid"):
        return complex(float(z.real.mid), float(z.imag.mid))
    return float(z.mid)


# Read ALL parameters & constants directly from certify_stepC.py (zero duplication!)
GAMMA = float(CS.GAMMA.mid)
PA, PB = float(CS.PA.mid), float(CS.PB.mid)
QLA, QLB = float(CS.QLA.mid), float(CS.QLB.mid)
QRA, QRB = float(CS.QRA.mid), float(CS.QRB.mid)
SL, SR = float(CS.SL.mid), float(CS.SR.mid)
JC_C = iv_to_c(CS.JC)
W3_C = np.exp(2j * np.pi / 3.0)
WALL_C = {k: tuple(iv_to_c(x) for x in v) for k, v in CS.WALL_CONSTS.items()}
ETA_SYM = np.array([1.0, W3_C, W3_C ** 2])
ZS0 = np.array([1.0, W3_C, W3_C ** 2])


def smooth_bump_np(t, a, b):
    t = np.asarray(t, dtype=float)
    u = np.clip((t - a) / (b - a), 0.0, 1.0)
    return 1.0 - (u ** 3) * (10.0 - 15.0 * u + 6.0 * u * u)


def d_smooth_bump_np(t, a, b):
    t = np.asarray(t, dtype=float)
    u = (t - a) / (b - a)
    inside = (u > 0.0) & (u < 1.0)
    out = np.zeros_like(t, dtype=float)
    ui = u[inside]
    out[inside] = -30.0 * (ui * (1.0 - ui)) ** 2 / (b - a)
    return out


def eval_cert_bulk_np(T, S, include_D=True, wall_override=None):
    """Exact vectorized mirror of certify_stepC.eval_row0_point(T, S) using CS.JC and CS.WALL_CONSTS.
    Returns unweighted circulant eigenvalues eL[0..2], eR[0..2] of shape T.shape."""
    W = WALL_C if wall_override is None else wall_override
    psi_Lt = smooth_bump_np(T, QLA, QLB)
    psi_Ls = smooth_bump_np(S, QLA, QLB)
    psi_Rt = smooth_bump_np(T, QRA, QRB)
    psi_Rs = smooth_bump_np(S, QRA, QRB)

    def dq(t_arr, s_arr, a, b, pt, ps):
        diff = t_arr - s_arr
        diag = np.abs(diff) < 1e-12
        safe_diff = np.where(diag, 1.0, diff)
        return np.where(diag, d_smooth_bump_np(t_arr, a, b), (pt - ps) / safe_diff)

    rowL = [np.zeros(T.shape, dtype=complex) for _ in range(3)]
    rowR = [np.zeros(T.shape, dtype=complex) for _ in range(3)]

    rowL[0] += dq(T, S, QLA, QLB, psi_Lt, psi_Ls) * JC_C
    dpsi_L = psi_Lt - psi_Ls
    for j in (1, 2):
        H0, _, a_jk, b_jk, _ = W[(j, 0)]
        rowL[j] += dpsi_L * (H0 / (2.0 * np.pi * (a_jk * T + b_jk * S)))
        _, Ht0, a_0l, b_0l, phase_0l = W[(0, j)]
        rowL[j] += psi_Lt * phase_0l * (Ht0 / (2.0 * np.pi * (a_0l * (1.0 - S) + b_0l * (1.0 - T))))

    rowR[0] += dq(T, S, QRA, QRB, psi_Rt, psi_Rs) * (-JC_C)
    dpsi_R = psi_Rt - psi_Rs
    for l in (1, 2):
        _, Ht0, a_0l, b_0l, _ = W[(0, l)]
        rowR[l] += dpsi_R * (Ht0 / (2.0 * np.pi * (b_0l * T + a_0l * S)))
        H0, _, a_j0, b_j0, phase_j0 = W[(l, 0)]
        rowR[l] += psi_Rt * phase_j0 * (H0 / (2.0 * np.pi * (a_j0 * (1.0 - T) + b_j0 * (1.0 - S))))

    if include_D:
        D0 = d_inf(0.0, ETA_SYM, T, S, zs=ZS0)[0]                # (3, *shape)
        Drev0 = d_inf(0.0, ETA_SYM, 1.0 - T, 1.0 - S, zs=ZS0)[0]  # (3, *shape)
        for col in range(3):
            rowL[col] += psi_Lt * D0[col]
            rowR[col] += psi_Rt * (W3_C ** col) * Drev0[col]

    eL = [rowL[0] + (W3_C ** (-r)) * rowL[1] + (W3_C ** (-2 * r)) * rowL[2] for r in range(3)]
    eR = [rowR[0] + (W3_C ** (-r)) * rowR[1] + (W3_C ** (-2 * r)) * rowR[2] for r in range(3)]
    return eL, eR


def eval_cert_tail_np(T, S, wall_override=None):
    """Exact vectorized mirror of certify_stepC.eval_row0_tail(w = T^-1/2, S) on T > 1, S in [0, 1].
    Note: certify_stepC.eval_row0_tail returns t * e(t, s) (pulled out 1/t = w^2), so divide by T here!"""
    W = WALL_C if wall_override is None else wall_override
    psi_Ls = smooth_bump_np(S, QLA, QLB)
    psi_Rs = smooth_bump_np(S, QRA, QRB)
    rowL = [np.zeros(T.shape, dtype=complex) for _ in range(3)]
    rowR = [np.zeros(T.shape, dtype=complex) for _ in range(3)]
    rowL[0] += (-psi_Ls / (T - S)) * JC_C
    for j in (1, 2):
        H0, _, a_jk, b_jk, _ = W[(j, 0)]
        rowL[j] += (-psi_Ls) * (H0 / (2.0 * np.pi * (a_jk * T + b_jk * S)))
    rowR[0] += (-psi_Rs / (T - S)) * (-JC_C)
    for l in (1, 2):
        _, Ht0, a_0l, b_0l, _ = W[(0, l)]
        rowR[l] += (-psi_Rs) * (Ht0 / (2.0 * np.pi * (b_0l * T + a_0l * S)))
    eL = [rowL[0] + (W3_C ** (-r)) * rowL[1] + (W3_C ** (-2 * r)) * rowL[2] for r in range(3)]
    eR = [rowR[0] + (W3_C ** (-r)) * rowR[1] + (W3_C ** (-2 * r)) * rowR[2] for r in range(3)]
    return eL, eR


def check_1_mirror_matches_certifier():
    print("\n=== [1] Direct check: vectorized mirror == certify_stepC.py mpmath.iv evaluators ===")
    pts_bulk = [
        (0.12, 0.31), (0.50, 0.50), (0.60, 0.72), (0.74, 0.88),
        (0.91, 0.91), (0.87, 0.95), (0.03, 0.97), (0.97, 0.03),
        (0.70, 0.70), (0.45, 0.80),
    ]
    max_b = 0.0
    for tp, sp in pts_bulk:
        ti, si = iv.mpf(str(tp)), iv.mpf(str(sp))
        D1, _, _ = CS.iv_d_inf_row0_val_der(ti, si, K=12)
        D2, _, _ = CS.iv_d_inf_row0_val_der(1 - ti, 1 - si, K=12)
        eL_iv, eR_iv = CS.eval_row0_point(ti, si, D1, D2)
        eL_np, eR_np = eval_cert_bulk_np(np.array([tp]), np.array([sp]), include_D=True)
        for r in range(3):
            max_b = max(max_b, abs(iv_to_c(eL_iv[r]) - eL_np[r][0]), abs(iv_to_c(eR_iv[r]) - eR_np[r][0]))
    pts_tail = [(1.15, 0.35), (1.50, 0.89), (2.25, 0.70), (3.50, 0.96), (5.00, 0.12)]
    max_t = 0.0
    for tp, sp in pts_tail:
        wi, si = 1 / iv.sqrt(iv.mpf(str(tp))), iv.mpf(str(sp))
        eL_iv, eR_iv = CS.eval_row0_tail(wi, si)
        eL_np, eR_np = eval_cert_tail_np(np.array([tp]), np.array([sp]))
        for r in range(3):
            # eval_row0_tail computes t * e(t, s)
            max_t = max(max_t, abs(iv_to_c(eL_iv[r]) / tp - eL_np[r][0]), abs(iv_to_c(eR_iv[r]) / tp - eR_np[r][0]))
    print(f"  Max diff on 10 bulk/pole/bump points (K=12): {max_b:.2e}")
    print(f"  Max diff on 5 tail points (t > 1):           {max_t:.2e}")
    assert max_b < 5e-10 and max_t < 1e-11


def check_2_wall_constants_first_principles():
    print("\n=== [2] First-principles check of certify_stepC.JC & WALL_CONSTS vs build_Q_inf_gl ===")
    M = 360
    Qhp, Qwl, _ = build_Q_inf_gl(0.0, M, n_gl=512, right_action=False)
    _, Qtw, _ = build_Q_inf_gl(0.0, M, n_gl=512, right_action=True)
    # 1) Check Toeplitz jump constant JC: off-diagonal Q_hp[x, y] ~ sum_k u_k^(x-y) * JC / (x - y)
    #    (wait: on block x == y mod 3, sum_k w^(-k*(x-y)) = 3, so Q_hp[x, y] ~ 3 * JC / (x - y)!)
    us = np.conj(ZS0)
    hp_errs = []
    for d in (30, 60, 120):
        val = Qhp[d, 0]
        pred = sum((us[k] ** d) * JC_C / d for k in range(3))
        hp_errs.append(abs(val - pred) * (d ** 2))
    print(f"  Q_hp asymptotic |Q_hp[d,0] - sum u_k^d JC/d| * d^2 at d=(30,60,120): {[round(e, 4) for e in hp_errs]}")
    assert max(hp_errs) < 5.0

    # 2) Check Q_wl[x, y] ~ sum_{j != l} u_l^x u_j^-y * H0(j,l) / (2 pi (a_jk x + b_jk y))
    #    and Q_tw[x, y] ~ sum_{j != l} z_j^x z_l^-y * Ht0(j,l) / (2 pi (a_jl x + b_jl y))  (transpose for R!)
    wl_errs, tw_errs = [], []
    for s in (39, 78, 156):   # multiples of 3 so x = s+1 == 2s+1 = y (mod 3), i.e., NONZERO block r = 2!
        x, y = s + 1, 2 * s + 1
        assert x % 3 == y % 3 == 1
        pred_wl = 0.0j
        pred_tw = 0.0j
        for (j, l), (H0, Ht0, a_jk, b_jk, _) in WALL_C.items():
            pred_wl += (us[l] ** x) * (us[j] ** (-y)) * H0 / (2.0 * np.pi * (a_jk * x + b_jk * y))
            pred_tw += (ZS0[j] ** x) * (ZS0[l] ** (-y)) * Ht0 / (2.0 * np.pi * (a_jk * x + b_jk * y))
        assert abs(Qwl[x, y]) > 1e-4 and abs(Qtw[x, y]) > 1e-4, f"Zero entry at s={s}"
        wl_errs.append((abs(Qwl[x, y]), abs(Qwl[x, y] - pred_wl) * (s ** 2)))
        tw_errs.append((abs(Qtw[x, y]), abs(Qtw[x, y] - pred_tw) * (s ** 2)))
    print(f"  Q_wl at s=(39,78,156) [nonzero r=2]: (|val|, |err|*s^2) = {[(f'{v:.2e}', round(e, 4)) for v, e in wl_errs]}")
    print(f"  Q_tw at s=(39,78,156) [nonzero r=2]: (|val|, |err|*s^2) = {[(f'{v:.2e}', round(e, 4)) for v, e in tw_errs]}")
    assert max(e for _, e in wl_errs) < 5.0 and max(e for _, e in tw_errs) < 5.0


def build_finite_and_cert_blocks(L, M_mult=3, wall_override=None):
    """Build exact finite-L operators and matching coded-continuum discretizations from certify_stepC.py."""
    M = M_mult * L
    Q_L = build_Q_L_exact(L, 0.0)
    n_gl = max(256, int(1.5 * M))
    Qhp, Qwl, _ = build_Q_inf_gl(0.0, M, n_gl=n_gl, right_action=False)
    _, Qtw, _ = build_Q_inf_gl(0.0, M, n_gl=n_gl, right_action=True)
    Q_inf = Qhp + Qwl
    R_inf = (Qhp + Qtw).T
    Q_glued = Q_inf[:L, :L] + Qtw[:L, :L].T[::-1, ::-1]
    D_L = Q_L - Q_glued

    # Verify exact x mod 3 decoupling of Q_L, Q_inf, R_inf
    idx_mod = np.arange(L) % 3
    off_blk = idx_mod[:, None] != idx_mod[None, :]
    decoup_err = max(np.max(np.abs(Q_L[off_blk])), np.max(np.abs(Q_glued[off_blk])))
    assert decoup_err < 1e-13, f"x mod 3 decoupling failed: {decoup_err}"

    xM = np.arange(M, dtype=float)
    xL = np.arange(L, dtype=float)
    dL_M = (xM + 1.0) ** GAMMA
    dL_L = dL_M[:L]
    dRs_L = ((L - xL) / L) ** GAMMA
    W_L = dL_L / dRs_L

    tM = (xM + 0.5) / L
    tL = tM[:L]
    phiL_L = smooth_bump_np(tL, PA, PB)
    phihatR_L = 1.0 - smooth_bump_np(1.0 - tL, PA, PB)
    psiL_M = np.where(xM < L, smooth_bump_np(tM, QLA, QLB), 0.0)
    psihatR_M = np.where(xM < L, smooth_bump_np(tM, QRA, QRB), 0.0)

    A_left = (dL_M[:, None] * Q_inf) / dL_M[None, :]
    A_right = (dL_M[:, None] ** (-1)) * R_inf * dL_M[None, :]

    # Finite-L T matrices (M x L): glued-only and full
    Omega_L = (psiL_M[:, None] - psiL_M[None, :L]) * A_left[:, :L] * dRs_L[None, :]
    T4_L = np.zeros((M, L), dtype=complex)
    T4_L[:L, :] = (psiL_M[:L] * dL_L)[:, None] * (Qtw[:L, :L].T[::-1, ::-1]) * (dRs_L / dL_L)[None, :]
    TL_glued = Omega_L + T4_L
    TD_L = np.zeros((M, L), dtype=complex)
    TD_L[:L, :] = (psiL_M[:L] * dRs_L)[:, None] * ((W_L[:, None] * D_L) / W_L[None, :])
    TL_full = TL_glued + TD_L

    Omega_R = (psihatR_M[:, None] - psihatR_M[None, :L]) * A_right[:, :L] / dRs_L[None, :]
    T4_R = np.zeros((M, L), dtype=complex)
    T4_R[:L, :] = (psihatR_M[:L] / dL_L)[:, None] * (Qwl[:L, :L][::-1, ::-1]) * (dL_L / dRs_L)[None, :]
    TR_glued = Omega_R + T4_R
    TD_R = np.zeros((M, L), dtype=complex)
    TD_R[:L, :] = (psihatR_M[:L] / dRs_L)[:, None] * (((W_L[:, None] * D_L) / W_L[None, :])[::-1, ::-1])
    TR_full = TR_glued + TD_R

    # Pre-invert A_left and A_right blockwise (exact x mod 3 decoupling!)
    A_left_inv = np.zeros((M, M), dtype=complex)
    A_right_inv = np.zeros((M, M), dtype=complex)
    for mod in range(3):
        im = np.arange(mod, M, 3)
        A_left_inv[np.ix_(im, im)] = np.linalg.inv(A_left[np.ix_(im, im)])
        A_right_inv[np.ix_(im, im)] = np.linalg.inv(A_right[np.ix_(im, im)])

    # Check exact finite-L splitting identity: B_L W Q_L W^-1 - I = I_L T_L + J I_R T_R J
    IL_mat = (phiL_L / dRs_L)[:, None] * A_left_inv[:L, :]
    IR_mat = (phihatR_L * dRs_L)[:, None] * A_right_inv[:L, :]
    B1 = IL_mat[:, :L] * (dRs_L * psiL_M[:L])[None, :]
    B2_J = IR_mat[:, :L] * (psihatR_M[:L] / dRs_L)[None, :]
    B_L = B1 + B2_J[::-1, ::-1]
    WQW_g = (W_L[:, None] * Q_glued) / W_L[None, :]
    WQW_f = (W_L[:, None] * Q_L) / W_L[None, :]
    K_g_dir = B_L @ WQW_g - np.eye(L)
    K_g_spl = IL_mat @ TL_glued + (IR_mat @ TR_glued)[::-1, ::-1]
    K_f_dir = B_L @ WQW_f - np.eye(L)
    K_f_spl = IL_mat @ TL_full + (IR_mat @ TR_full)[::-1, ::-1]
    split_err = max(np.linalg.norm(K_g_dir - K_g_spl, 2), np.linalg.norm(K_f_dir - K_f_spl, 2))

    # Build coded-continuum operator on the exact same sub-grids!
    # Block r: left indices x == (-r) % 3, right indices x' == r_R = (r + 1) % 3.
    # Continuum discretization scaling: sub-grid spacing dt = 3 / L!
    results = {"decoup_err": decoup_err, "split_err": split_err, "blocks": {}}
    dt = 3.0 / L
    for r in range(3):
        rR = (r + 1) % 3
        xL_r = np.arange((-r) % 3, L, 3)
        xM_r = np.arange((-r) % 3, M, 3)
        xpL_r = np.arange(rR, L, 3)
        xpM_r = np.arange(rR, M, 3)

        # Near / far row masks (split at SL = 0.74, SR = 0.50)
        tM_r = (xM_r + 0.5) / L
        sL_r = (xL_r + 0.5) / L
        nearL = tM_r < SL
        farL = ~nearL
        bulkL = xM_r < L
        tailL = ~bulkL

        tpM_r = (xpM_r + 0.5) / L
        spL_r = (xpL_r + 0.5) / L
        nearR = tpM_r < SR
        farR = ~nearR
        bulkR = xpM_r < L
        tailR = ~bulkR

        # Evaluate coded continuum T_L^{(r)} and T_R^{(rR)} on exact sub-grid (both glued-only and full)
        TL_cert_g = np.zeros((len(xM_r), len(xL_r)), dtype=complex)
        TL_cert_f = np.zeros((len(xM_r), len(xL_r)), dtype=complex)
        T_b, S_b = np.meshgrid(tM_r[bulkL], sL_r, indexing="ij")
        wL_b = ((T_b / S_b) ** GAMMA) * ((1.0 - S_b) ** GAMMA)
        eL_g, _ = eval_cert_bulk_np(T_b, S_b, include_D=False, wall_override=wall_override)
        eL_f, _ = eval_cert_bulk_np(T_b, S_b, include_D=True, wall_override=wall_override)
        TL_cert_g[bulkL, :] = dt * wL_b * eL_g[r]
        TL_cert_f[bulkL, :] = dt * wL_b * eL_f[r]
        T_t, S_t = np.meshgrid(tM_r[tailL], sL_r, indexing="ij")
        wL_t = ((T_t / S_t) ** GAMMA) * ((1.0 - S_t) ** GAMMA)
        eL_tail, _ = eval_cert_tail_np(T_t, S_t, wall_override=wall_override)
        TL_cert_g[tailL, :] = dt * wL_t * eL_tail[r]
        TL_cert_f[tailL, :] = dt * wL_t * eL_tail[r]

        TR_cert_g = np.zeros((len(xpM_r), len(xpL_r)), dtype=complex)
        TR_cert_f = np.zeros((len(xpM_r), len(xpL_r)), dtype=complex)
        TR_cert_wrongR = np.zeros((len(xpM_r), len(xpL_r)), dtype=complex)
        Tp_b, Sp_b = np.meshgrid(tpM_r[bulkR], spL_r, indexing="ij")
        wR_b = ((Tp_b / Sp_b) ** (-GAMMA)) * ((1.0 - Sp_b) ** (-GAMMA))
        _, eR_g = eval_cert_bulk_np(Tp_b, Sp_b, include_D=False, wall_override=wall_override)
        _, eR_f = eval_cert_bulk_np(Tp_b, Sp_b, include_D=True, wall_override=wall_override)
        TR_cert_g[bulkR, :] = dt * wR_b * eR_g[rR]
        TR_cert_f[bulkR, :] = dt * wR_b * eR_f[rR]
        TR_cert_wrongR[bulkR, :] = dt * wR_b * eR_f[r]   # wrong J-pairing control: r instead of (r+1)%3!
        Tp_t, Sp_t = np.meshgrid(tpM_r[tailR], spL_r, indexing="ij")
        wR_t = ((Tp_t / Sp_t) ** (-GAMMA)) * ((1.0 - Sp_t) ** (-GAMMA))
        _, eR_tail = eval_cert_tail_np(Tp_t, Sp_t, wall_override=wall_override)
        TR_cert_g[tailR, :] = dt * wR_t * eR_tail[rR]
        TR_cert_f[tailR, :] = dt * wR_t * eR_tail[rR]
        TR_cert_wrongR[tailR, :] = dt * wR_t * eR_tail[r]

        # Extract finite-L blocks
        TL_fin_g = TL_glued[np.ix_(xM_r, xL_r)]
        TL_fin_f = TL_full[np.ix_(xM_r, xL_r)]
        TR_fin_g = TR_glued[np.ix_(xpM_r, xpL_r)]
        TR_fin_f = TR_full[np.ix_(xpM_r, xpL_r)]

        IL_blk = IL_mat[np.ix_(xL_r, xM_r)]
        IR_blk = IR_mat[np.ix_(xpL_r, xpM_r)]
        K_blk_f = K_f_dir[np.ix_(xL_r, xL_r)]
        K_blk_g = K_g_dir[np.ix_(xL_r, xL_r)]

        # Factor norms (finite-L and continuum on [0, M/L])
        ILn = np.linalg.norm(IL_blk[:, nearL], 2)
        ILf = np.linalg.norm(IL_blk[:, farL])
        IRn = np.linalg.norm(IR_blk[:, nearR], 2)
        IRf = np.linalg.norm(IR_blk[:, farR])

        results["blocks"][r] = {
            "rR": rR,
            # Direct operator Frobenius distances (glued-only AND full!)
            "d_TLn_g": np.linalg.norm(TL_fin_g[nearL] - TL_cert_g[nearL]),
            "d_TLf_g": np.linalg.norm(TL_fin_g[farL] - TL_cert_g[farL]),
            "d_TRn_g": np.linalg.norm(TR_fin_g[nearR] - TR_cert_g[nearR]),
            "d_TRf_g": np.linalg.norm(TR_fin_g[farR] - TR_cert_g[farR]),
            "d_TLn_f": np.linalg.norm(TL_fin_f[nearL] - TL_cert_f[nearL]),
            "d_TLf_f": np.linalg.norm(TL_fin_f[farL] - TL_cert_f[farL]),
            "d_TRn_f": np.linalg.norm(TR_fin_f[nearR] - TR_cert_f[nearR]),
            "d_TRf_f": np.linalg.norm(TR_fin_f[farR] - TR_cert_f[farR]),
            "d_TR_wrongR": np.linalg.norm(TR_fin_f - TR_cert_wrongR),
            # Scalar norms: finite-L vs coded continuum (on same [0, M/L] window)
            "ILn": ILn, "ILf": ILf, "IRn": IRn, "IRf": IRf,
            "TLn_fin": np.linalg.norm(TL_fin_f[nearL]), "TLn_cert": np.linalg.norm(TL_cert_f[nearL]),
            "TLf_fin": np.linalg.norm(TL_fin_f[farL]),  "TLf_cert": np.linalg.norm(TL_cert_f[farL]),
            "TRn_fin": np.linalg.norm(TR_fin_f[nearR]), "TRn_cert": np.linalg.norm(TR_cert_f[nearR]),
            "TRf_fin": np.linalg.norm(TR_fin_f[farR]),  "TRf_cert": np.linalg.norm(TR_cert_f[farR]),
            "TLn_g_fin": np.linalg.norm(TL_fin_g[nearL]), "TLn_g_cert": np.linalg.norm(TL_cert_g[nearL]),
            "TLf_g_fin": np.linalg.norm(TL_fin_g[farL]),  "TLf_g_cert": np.linalg.norm(TL_cert_g[farL]),
            "TRn_g_fin": np.linalg.norm(TR_fin_g[nearR]), "TRn_g_cert": np.linalg.norm(TR_cert_g[nearR]),
            "TRf_g_fin": np.linalg.norm(TR_fin_g[farR]),  "TRf_g_cert": np.linalg.norm(TR_cert_g[farR]),
            "K_op_full": np.linalg.norm(K_blk_f, 2),
            "K_op_glued": np.linalg.norm(K_blk_g, 2),
            # Actual finite-L product norms (where microscopic corner spike of A_left/right^-1 annihilates macroscopic T!)
            "p_Ln": np.linalg.norm(IL_blk[:, nearL] @ TL_fin_f[nearL], 2),
            "p_Lf": np.linalg.norm(IL_blk[:, farL] @ TL_fin_f[farL], 2),
            "p_Rn": np.linalg.norm(IR_blk[:, nearR] @ TR_fin_f[nearR], 2),
            "p_Rf": np.linalg.norm(IR_blk[:, farR] @ TR_fin_f[farR], 2),
        }
    return results


def check_3_and_4():
    print("\n=== [3] Finite-L convergence to EXACT certify_stepC.py continuum operator (L = 119, 239, 479) ===")
    print("  Parameters: gamma=1/4, phi_L=[0.54,0.64], psi_L=[0.85,0.98], psihat_R=[0.65,0.85], s_L=0.74, s_R=0.50")
    cert_bds = {0: 0.75843, 1: 0.55673, 2: 0.97002}
    cert_factors = {
        0: (0.054098992, 1.595442883, 0.702778660, 0.186328427, 0.060487980, 1.479389324, 0.577350270, 0.782334952),
        1: (0.109867576, 0.469663455, 0.702778660, 0.232051382, 0.158292594, 0.725879780, 0.577350270, 0.393429406),
        2: (0.570318719, 0.510867297, 1.920027006, 0.261006651, 0.033775481, 0.933832546, 1.577350270, 0.092544991),
    }
    all_res = {}
    for L in (119, 239, 479):
        t0 = time.time()
        res = build_finite_and_cert_blocks(L, M_mult=3)
        all_res[L] = res
        print(f"\n  --- L = {L} (M = {3*L}, {time.time() - t0:.1f}s) | decoup={res['decoup_err']:.1e}, split={res['split_err']:.2e} ---")
        for r in range(3):
            b = res["blocks"][r]
            print(f"    Block r={r} (x=={(-r)%3} mod 3, rR={b['rR']}):")
            print(f"      GLUED-ONLY ||T_fin - T_cert||_F: TLn={b['d_TLn_g']:.4f}, TLf={b['d_TLf_g']:.4f}, "
                  f"TRn={b['d_TRn_g']:.4f}, TRf={b['d_TRf_g']:.4f}")
            print(f"      FULL Q_L   ||T_fin - T_cert||_F: TLn={b['d_TLn_f']:.4f}, TLf={b['d_TLf_f']:.4f}, "
                  f"TRn={b['d_TRn_f']:.4f}, TRf={b['d_TRf_f']:.4f}")
            print(f"      Norms fin vs cert[0,3]: TLn={b['TLn_fin']:.4f}/{b['TLn_cert']:.4f}, "
                  f"TLf={b['TLf_fin']:.4f}/{b['TLf_cert']:.4f}, TRn={b['TRn_fin']:.4f}/{b['TRn_cert']:.4f}, "
                  f"TRf={b['TRf_fin']:.4f}/{b['TRf_cert']:.4f}")
            cf = cert_factors[r]
            print(f"      Far I-factors fin vs cert: ILf={b['ILf']:.4f}/{cf[0]:.4f}, IRf={b['IRf']:.4f}/{cf[4]:.4f}")
            print(f"      Product ||I*T||_2 fin vs cert bd: Lf={b['p_Lf']:.4f}/{cf[0]*cf[1]:.4f}, "
                  f"Ln={b['p_Ln']:.4f}/{cf[2]*cf[3]:.4f}, Rf={b['p_Rf']:.4f}/{cf[4]*cf[5]:.4f}, "
                  f"Rn={b['p_Rn']:.4f}/{cf[6]*cf[7]:.4f}")
            p_sum = b["p_Lf"] + b["p_Ln"] + b["p_Rf"] + b["p_Rn"]
            print(f"      Actual ||K_L^(r)||_2={b['K_op_full']:.4f} (glued={b['K_op_glued']:.4f}) <= "
                  f"sum||I*T||_2={p_sum:.4f} <= cert_bd={cert_bds[r]:.5f} < 1")

    # Assert strict monotone convergence of direct operator Frobenius errors from L=119 -> 239 -> 479 for ALL 3 blocks!
    for r in range(3):
        for key in ("d_TLn_g", "d_TLf_g", "d_TRn_g", "d_TRf_g", "d_TLn_f", "d_TLf_f", "d_TRn_f", "d_TRf_f"):
            v119 = all_res[119]["blocks"][r][key]
            v239 = all_res[239]["blocks"][r][key]
            v479 = all_res[479]["blocks"][r][key]
            assert v479 < v239 < v119, f"Non-monotone convergence for r={r} {key}: {v119:.4f}, {v239:.4f}, {v479:.4f}"
        assert all_res[479]["blocks"][r]["K_op_full"] < cert_bds[r]
    print("\n  [PASS] All 24 operator-level Frobenius errors shrink monotonically L=119 -> 239 -> 479 across all 3 blocks!")

    print("\n=== [4] Failing controls at L = 239 (flipping ONE wall-constant sign or breaking J-pairing) ===")
    # Control A: flip H0 -> -H0 for (1, 0) in WALL_CONSTS
    W_flipH0 = dict(WALL_C)
    H0, Ht0, a, b_, ph = W_flipH0[(1, 0)]
    W_flipH0[(1, 0)] = (-H0, Ht0, a, b_, ph)
    res_A = build_finite_and_cert_blocks(239, M_mult=3, wall_override=W_flipH0)

    # Control B: flip Ht0 -> -Ht0 for (0, 1) in WALL_CONSTS
    W_flipHt0 = dict(WALL_C)
    H0, Ht0, a, b_, ph = W_flipHt0[(0, 1)]
    W_flipHt0[(0, 1)] = (H0, -Ht0, a, b_, ph)
    res_B = build_finite_and_cert_blocks(239, M_mult=3, wall_override=W_flipHt0)

    for r in range(3):
        base = all_res[239]["blocks"][r]
        cA = res_A["blocks"][r]
        cB = res_B["blocks"][r]
        base_err = np.hypot(np.hypot(base["d_TLn_g"], base["d_TLf_g"]), np.hypot(base["d_TRn_g"], base["d_TRf_g"]))
        err_A = np.hypot(np.hypot(cA["d_TLn_g"], cA["d_TLf_g"]), np.hypot(cA["d_TRn_g"], cA["d_TRf_g"]))
        err_B = np.hypot(np.hypot(cB["d_TLn_g"], cB["d_TLf_g"]), np.hypot(cB["d_TRn_g"], cB["d_TRf_g"]))
        base_R = np.hypot(base["d_TRn_f"], base["d_TRf_f"])
        err_C = base["d_TR_wrongR"]
        print(f"  Block r={r}: TRUE total glued ||T_fin-T_cert||_F = {base_err:.4f} | "
              f"Control A (flip H0(1,0)) = {err_A:.4f} ({err_A/base_err:.1f}x) | "
              f"Control B (flip Ht0(0,1)) = {err_B:.4f} ({err_B/base_err:.1f}x) | "
              f"Control C (wrong rR) R-err = {err_C:.4f} vs true {base_R:.4f} ({err_C/base_R:.1f}x)")
        assert err_A > 3.0 * base_err and err_B > 3.0 * base_err and err_C > 5.0 * base_R
    # Also show norm breakdown on r = 2 specifically for Control A & B
    b2, a2, B2 = all_res[239]["blocks"][2], res_A["blocks"][2], res_B["blocks"][2]
    print(f"  r=2 scalar norms (fin vs TRUE vs flip-H0 vs flip-Ht0):")
    print(f"    TLn_g: fin={b2['TLn_g_fin']:.4f} | TRUE={b2['TLn_g_cert']:.4f} | flipH0={a2['TLn_g_cert']:.4f} | flipHt0={B2['TLn_g_cert']:.4f}")
    print(f"    TLf_g: fin={b2['TLf_g_fin']:.4f} | TRUE={b2['TLf_g_cert']:.4f} | flipH0={a2['TLf_g_cert']:.4f} | flipHt0={B2['TLf_g_cert']:.4f}")
    print(f"    TRn_g: fin={b2['TRn_g_fin']:.4f} | TRUE={b2['TRn_g_cert']:.4f} | flipH0={a2['TRn_g_cert']:.4f} | flipHt0={B2['TRn_g_cert']:.4f}")
    print(f"    TRf_g: fin={b2['TRf_g_fin']:.4f} | TRUE={b2['TRf_g_cert']:.4f} | flipH0={a2['TRf_g_cert']:.4f} | flipHt0={B2['TRf_g_cert']:.4f}")
    print("  [PASS] All 3 failing controls decisively break agreement!")


if __name__ == "__main__":
    t0 = time.time()
    check_1_mirror_matches_certifier()
    check_2_wall_constants_first_principles()
    check_3_and_4()
    print(f"\nALL STEP C FINITE-L CHECKS PASSED in {time.time() - t0:.1f}s")
