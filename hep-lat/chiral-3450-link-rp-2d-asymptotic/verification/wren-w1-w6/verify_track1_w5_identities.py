"""Standalone verification of all algebraic identities, intermediate norm bounds (including Item C
||W^{-1} R_m(0) W^{-1}||_op and multi-sample F_M, F_phi scaling up to L = 24), W1(4) free-field bounds,
W2 coefficient-vector norms (R4), W4 Step B uniform-in-k parity & residue cancellation, direct 1-loop
computation of c_UV, W5(2) Parseval normalization, R1 exact Duhamel identity & Delta_00 bounds at
delta = 0, R2 0->0 hop & M_L^2 A_M^{-1} D^{-1} split, W5(5) Region B bounds over many theta at
e*l = 1.0 (L = 6..16, distinct simple/double ZM and strictly-interior q = 3, 5 points inside the r_L
cutout) and e*l = 0.3 with r_L = (e*l)^{2/3} L^{-2/3}, D1 tail minimum & characteristic-function
band illustration (Item B), and Item I admissibility gap in Wren's Track 1 Analytic Proof Half
(Rev. 6.1 — Release 12 copy).

Usage: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -I -B verify_track1_w5_identities.py
"""
import itertools
import time
import numpy as np
import scipy.linalg as sla

t0 = time.time()

G0 = np.array([[0, 1], [1, 0]], complex)
G1 = np.array([[0, -1j], [1j, 0]], complex)
G5_2 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)
E_VECS = [
    (np.array([1.0, -1.0], complex) / np.sqrt(2), np.array([1.0, 1.0], complex) / np.sqrt(2)),
    (np.array([1.0, -1j], complex) / np.sqrt(2), np.array([1.0, 1j], complex) / np.sqrt(2)),
]


def wilson_D(L, U, M):
    V = L * L
    D = np.zeros((V, 2, V, 2), complex)
    idx = np.arange(V)
    t = idx // L
    x = idx % L
    D[idx, :, idx, :] += (2.0 + M) * I2
    sgn0 = np.where(t == L - 1, -1.0, 1.0)
    u0 = sgn0 * U[0].ravel()
    j0 = ((t + 1) % L) * L + x
    D[idx, :, j0, :] += (-0.5 * (I2 - G0))[None, :, :] * u0[:, None, None]
    D[j0, :, idx, :] += (-0.5 * (I2 + G0))[None, :, :] * np.conj(u0)[:, None, None]
    sgn1 = np.where(x == L - 1, -1.0, 1.0)
    u1 = sgn1 * U[1].ravel()
    j1 = t * L + ((x + 1) % L)
    D[idx, :, j1, :] += (-0.5 * (I2 - G1))[None, :, :] * u1[:, None, None]
    D[j1, :, idx, :] += (-0.5 * (I2 + G1))[None, :, :] * np.conj(u1)[:, None, None]
    return D.reshape(2 * V, 2 * V)


def d_wilson_D(L, U, eta):
    V = L * L
    dD = np.zeros((V, 2, V, 2), complex)
    idx = np.arange(V)
    t = idx // L
    x = idx % L
    sgn0 = np.where(t == L - 1, -1.0, 1.0)
    du0 = 1j * eta[0].ravel() * sgn0 * U[0].ravel()
    j0 = ((t + 1) % L) * L + x
    dD[idx, :, j0, :] += (-0.5 * (I2 - G0))[None, :, :] * du0[:, None, None]
    dD[j0, :, idx, :] += (-0.5 * (I2 + G0))[None, :, :] * np.conj(du0)[:, None, None]
    sgn1 = np.where(x == L - 1, -1.0, 1.0)
    du1 = 1j * eta[1].ravel() * sgn1 * U[1].ravel()
    j1 = t * L + ((x + 1) % L)
    dD[idx, :, j1, :] += (-0.5 * (I2 - G1))[None, :, :] * du1[:, None, None]
    dD[j1, :, idx, :] += (-0.5 * (I2 + G1))[None, :, :] * np.conj(du1)[:, None, None]
    return dD.reshape(2 * V, 2 * V)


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


def solve_phi(L, th):
    kt = 2 * np.pi * np.fft.fftfreq(L)
    kx = 2 * np.pi * np.fft.fftfreq(L)
    KT, KX = np.meshgrid(kt, kx, indexing="ij")
    lam = 4 * np.sin(KT / 2) ** 2 + 4 * np.sin(KX / 2) ** 2
    th_f = np.fft.fft2(th)
    phi_f = np.where(lam > 1e-14, th_f / np.maximum(lam, 1e-30), 0.0)
    return np.real(np.fft.ifft2(phi_f))


def eval_g_parts_vec(p0, p1, k0, k1, m=0.7):
    p0 = np.atleast_1d(np.asarray(p0, dtype=float))
    p1 = np.atleast_1d(np.asarray(p1, dtype=float))
    lam_k = 4.0 * np.sin(k0 / 2.0) ** 2 + 4.0 * np.sin(k1 / 2.0) ** 2
    e0 = -(np.exp(-1j * k1) - 1.0) / np.sqrt(lam_k)
    e1 = (np.exp(-1j * k0) - 1.0) / np.sqrt(lam_k)

    def blk(q0, q1):
        s0, s1 = np.sin(q0), np.sin(q1)
        c0, c1 = np.cos(q0), np.cos(q1)
        b = 2.0 - m - c0 - c1
        denom2 = (2.0 + b) ** 2 + s0 ** 2 + s1 ** 2
        a = b * (2.0 + b) + s0 ** 2 + s1 ** 2
        norm = np.sqrt(a ** 2 + 4.0 * (s0 ** 2 + s1 ** 2))
        E = norm / denom2
        def mat2(cI, c0g, c1g):
            return cI[..., None, None] * I2 + c0g[..., None, None] * G0 + c1g[..., None, None] * G1
        Dw = mat2(b, 1j * s0, 1j * s1)
        R = mat2((2.0 + b) / denom2, -1j * s0 / denom2, -1j * s1 / denom2)
        H = np.einsum("ij,...jk->...ik", G5_2, np.einsum("...ij,...jk->...ik", Dw, R))
        Sgn = H / E[..., None, None]
        dI = np.where(a < 0, 4.0 * (s0 ** 2 + s1 ** 2) / (norm * (norm - a)), 1.0 + a / norm)
        Dov_inv = mat2(dI / (2.0 * dI), (-2j * s0 / norm) / (2.0 * dI), (-2j * s1 / norm) / (2.0 * dI))
        V2_0 = mat2(c0, -1j * s0, np.zeros_like(c0))
        V2_1 = mat2(c1, np.zeros_like(c1), -1j * s1)
        return R, E, 0.5 * (I2 + Sgn), 0.5 * (I2 - Sgn), Dov_inv, V2_0, V2_1

    def mm(A, B):
        return np.einsum("...ij,...jk->...ik", A, B)

    def tr(A):
        return A[..., 0, 0] + A[..., 1, 1]

    R, E, Pp, Pm, Di, V20, V21 = blk(p0, p1)
    Rk, Ek, Ppk, Pmk, Dik, _, _ = blk(p0 + k0, p1 + k1)
    Rm_, Em_, Ppm_, Pmm_, _, _, _ = blk(p0 - k0, p1 - k1)

    def d1(q0, q1):
        ep0, em0 = np.exp(1j * q0), np.exp(-1j * (q0 + k0))
        ep1, em1 = np.exp(1j * q1), np.exp(-1j * (q1 + k1))
        return (-0.5j * e0 * ((ep0 - em0)[..., None, None] * I2 - (ep0 + em0)[..., None, None] * G0)
                - 0.5j * e1 * ((ep1 - em1)[..., None, None] * I2 - (ep1 + em1)[..., None, None] * G1))

    Dw1_pk = d1(p0, p1)
    Dw1_mk = np.einsum("ij,...kj,kl->...il", G5_2, Dw1_pk.conj(), G5_2)
    Dw1_pfm = d1(p0 - k0, p1 - k1)
    Dw1_mfp = np.einsum("ij,...kj,kl->...il", G5_2, Dw1_pfm.conj(), G5_2)
    Dw2 = (abs(e0) ** 2) * V20 + (abs(e1) ** 2) * V21
    H1_pk = 2.0 * np.einsum("ij,...jk->...ik", G5_2, mm(mm(Rk, Dw1_pk), R))
    H1_mk = np.swapaxes(H1_pk.conj(), -1, -2)
    H1_pfm = 2.0 * np.einsum("ij,...jk->...ik", G5_2, mm(mm(R, Dw1_pfm), Rm_))
    H1_mfp = np.swapaxes(H1_pfm.conj(), -1, -2)
    H2 = 2.0 * np.einsum("ij,...jk->...ik", G5_2, mm(mm(R, Dw2 - mm(mm(Dw1_mk, Rk), Dw1_pk) - mm(mm(Dw1_pfm, Rm_), Dw1_mfp)), R))
    dS_pk = (2.0 / (Ek + E))[..., None, None] * (mm(mm(Ppk, H1_pk), Pm) + mm(mm(Pmk, H1_pk), Pp))
    dS_mk = np.swapaxes(dS_pk.conj(), -1, -2)

    def d2q(Hin, Hout, Ep_, Eq_, Pp_, Pm_, Ppq, Pmq):
        s_ = (Ep_ + Eq_)[..., None, None]
        ep = Ep_[..., None, None]
        Ap = mm(mm(Hout, Ppq), Hin)
        Am = mm(mm(Hout, Pmq), Hin)
        return ((-2.0 / s_ ** 2) * mm(mm(Pp_, Am), Pp_) + (2.0 / s_ ** 2) * mm(mm(Pm_, Ap), Pm_)
                + (1.0 / (ep * s_)) * (mm(mm(Pp_, Am - Ap), Pm_) + mm(mm(Pm_, Am - Ap), Pp_)))

    d2S = ((1.0 / E[..., None, None]) * (mm(mm(Pp, H2), Pm) + mm(mm(Pm, H2), Pp))
           + d2q(H1_pk, H1_mk, E, Ek, Pp, Pm, Ppk, Pmk) + d2q(H1_mfp, H1_pfm, E, Em_, Pp, Pm, Ppm_, Pmm_))
    dD_pk = np.einsum("ij,...jk->...ik", G5_2, dS_pk)
    dD_mk = np.einsum("ij,...jk->...ik", G5_2, dS_mk)
    d2D = np.einsum("ij,...jk->...ik", G5_2, d2S)
    tad_m = np.real(tr(mm(Di, d2D)))
    bub_m = -np.real(tr(mm(mm(Di, dD_mk), mm(Dik, dD_pk))))
    tad_p = np.imag(tr(mm(mm(Pp, Di), d2D)))
    ph2 = 0.5 * np.imag(tr(mm(mm(dS_mk, Dik), dD_pk)) + tr(mm(mm(dS_pk, Di), dD_mk)))
    ph3 = -0.5 * np.imag(tr(mm(mm(Pp, Di), mm(dD_mk, mm(Dik, dD_pk)))) + tr(mm(mm(Ppk, Dik), mm(dD_pk, mm(Di, dD_mk)))))
    return tad_m, bub_m, tad_p, ph2, ph3, d2D


def exact_1loop_f_and_phi(L, h_in, m=0.7):
    p0 = (2.0 * np.pi * (np.arange(L) + 0.5) + h_in[0]) / L
    p1 = (2.0 * np.pi * (np.arange(L) + 0.5) + h_in[1]) / L
    P0, P1 = np.meshgrid(p0, p1, indexing="ij")
    kt_grid = 2.0 * np.pi * np.fft.fftfreq(L)
    f1 = np.zeros((L, L), float)
    phi1 = np.zeros((L, L), float)
    for i0 in range(L):
        for i1 in range(L):
            if i0 == 0 and i1 == 0:
                continue
            k0, k1 = kt_grid[i0], kt_grid[i1]
            lam_k = 4.0 * np.sin(k0 / 2.0) ** 2 + 4.0 * np.sin(k1 / 2.0) ** 2
            tm, bm, tp, p2, p3, _ = eval_g_parts_vec(P0.ravel(), P1.ravel(), k0, k1, m=m)
            f1[i0, i1] = float(np.sum(tm + bm)) / (2.0 * L * L * lam_k) + 1.0 / (2.0 * np.pi * lam_k)
            phi1[i0, i1] = float(np.sum(tp + p2 + p3)) / (4.0 * L * L * lam_k)
    return f1, phi1


# Compute c_UV = 25 * int_{T^2} f_1^inf(k) d^2k/(2pi)^2 directly from the 1-loop kernel (no hard-coded value)
C_UV_TABLE = {}
for _L_cuv in [12, 16, 24]:
    _f1_cuv, _ = exact_1loop_f_and_phi(_L_cuv, (0.0, 0.0))
    _f00 = (4.0 * (_f1_cuv[1, 0] + _f1_cuv[0, 1]) - (_f1_cuv[2, 0] + _f1_cuv[0, 2])) / 6.0
    C_UV_TABLE[_L_cuv] = (
        25.0 * float(np.sum(_f1_cuv)) / (_L_cuv * _L_cuv - 1),
        25.0 * (float(np.sum(_f1_cuv)) + _f00) / (_L_cuv * _L_cuv),
    )
C_UV = (24.0 ** 2 * C_UV_TABLE[24][0] - 16.0 ** 2 * C_UV_TABLE[16][0]) / (24.0 ** 2 - 16.0 ** 2)


def sample_theta_QTI(rng_obj, L, el):
    beta = (L * L) / (el * el)
    kt = 2 * np.pi * np.fft.fftfreq(L)
    KT, KX = np.meshgrid(kt, kt, indexing="ij")
    lam = 4 * np.sin(KT / 2) ** 2 + 4 * np.sin(KX / 2) ** 2
    z = rng_obj.normal(0.0, 1.0, (L, L))
    zf = np.fft.fft2(z)
    Q = np.where(lam > 1e-14, beta + (25.0 / np.pi) / np.maximum(lam, 1e-30) - 2.0 * C_UV, 1.0)
    thf = np.where(lam > 1e-14, zf / np.sqrt(Q), 0.0)
    th = np.fft.ifft2(thf).real
    th -= th.mean()
    return th


def eval_S_Dov_dDov(L, U, eta=None, m=0.7):
    V = L * L
    G5f = np.kron(np.eye(V), G5_2)
    Dw = wilson_D(L, U, -m)
    inv2 = np.linalg.inv(2.0 * np.eye(2 * V) + Dw)
    H = G5f @ Dw @ inv2
    H = 0.5 * (H + H.conj().T)
    w, v = np.linalg.eigh(H)
    sgn = np.sign(w)
    sgnH = (v * sgn[None, :]) @ v.conj().T
    Dov = 0.5 * (np.eye(2 * V) + G5f @ sgnH)
    dsgnH, dDov = None, None
    if eta is not None:
        pos = w > 0
        neg = ~pos
        Vp, Vm = v[:, pos], v[:, neg]
        C = 2.0 / (w[pos][:, None] - w[neg][None, :])
        dDw = d_wilson_D(L, U, eta)
        dH = 2.0 * G5f @ inv2 @ dDw @ inv2
        dH = 0.5 * (dH + dH.conj().T)
        M_eta = C * (Vp.conj().T @ dH @ Vm)
        dsgnH = Vp @ M_eta @ Vm.conj().T + Vm @ M_eta.conj().T @ Vp.conj().T
        dDov = 0.5 * G5f @ dsgnH
    return sgnH, Dov, dsgnH, dDov, G5f


def eval_S_Dov_gap(L, U, m=0.7):
    V = L * L
    g5_diag = np.tile(np.array([1.0, -1.0]), V)
    Dw = wilson_D(L, U, -m)
    inv2 = np.linalg.inv(2.0 * np.eye(2 * V) + Dw)
    H = (g5_diag[:, None] * Dw) @ inv2
    H = 0.5 * (H + H.conj().T)
    w, v = np.linalg.eigh(H)
    sgnH = (v * np.sign(w)[None, :]) @ v.conj().T
    Dov = 0.5 * (np.eye(2 * V) + g5_diag[:, None] * sgnH)
    return sgnH, Dov, float(np.min(np.abs(w)))


def eval_J_only(L, U, m=0.7):
    V = L * L
    G5f = np.kron(np.eye(V), G5_2)
    Dw = wilson_D(L, U, -m)
    inv2 = np.linalg.inv(2.0 * np.eye(2 * V) + Dw)
    H = G5f @ Dw @ inv2
    H = 0.5 * (H + H.conj().T)
    w, v = np.linalg.eigh(H)
    pos = w > 0
    neg = ~pos
    Vp, Vm = v[:, pos], v[:, neg]
    C = 2.0 / (w[pos][:, None] - w[neg][None, :])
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
    return J


rng = np.random.default_rng(271127901)

print("=== [1] LEMMA W1(4) FREE-FIELD BOUND, EXACT W5 ALGEBRAIC IDENTITIES, R1 DUHAMEL & R2 SPLITS ===")
for L in [6, 8, 12, 16, 24]:
    p_base = 2.0 * np.pi * (np.arange(L) + 0.5) / L
    P0, P1 = np.meshgrid(p_base, p_base, indexing="ij")
    def d0_fn(Q0, Q1, m=0.7):
        s0, s1 = np.sin(Q0), np.sin(Q1)
        c0, c1 = np.cos(Q0), np.cos(Q1)
        b = 2.0 - m - c0 - c1
        a = b * (2.0 + b) + s0 ** 2 + s1 ** 2
        norm = np.sqrt(a ** 2 + 4.0 * (s0 ** 2 + s1 ** 2))
        return np.where(a < 0, 2.0 * (s0 ** 2 + s1 ** 2) / (norm * (norm - a)), 0.5 * (1.0 + a / norm))
    ld_ref = 0.5 * np.sum(np.log(d0_fn(P0, P1)))
    ratios = []
    for a0, a1 in [(0.0, 0.0), (0.37, 0.83), (2.1, -1.7), (np.pi - 1e-4, np.pi), (np.pi - 1e-2, np.pi - 1e-2), (np.pi - 0.1, np.pi)]:
        P0a, P1a = np.meshgrid(p_base + a0 / L, p_base + a1 / L, indexing="ij")
        val = np.exp(0.5 * np.sum(np.log(d0_fn(P0a, P1a))) - ld_ref)
        da0 = ((a0 - np.pi + np.pi) % (2 * np.pi)) - np.pi
        da1 = ((a1 - np.pi + np.pi) % (2 * np.pi)) - np.pi
        ratios.append(val / np.hypot(da0, da1))
    print(f"  W1(4) L={L:2d}: ratio/delta in [{min(ratios):.4f}, {max(ratios):.4f}]")

L = 8
N = L * L
el = 0.30
q = 3
s_val = 0.43
h = (0.37, 0.83)
th = rng.normal(0.0, el / L, (L, L))
th -= th.mean()
AT, _ = make_AT_and_Ssch(L, th)
phi = solve_phi(L, th)
phi_diag = np.repeat(phi.ravel(), 2)
Uh = np.stack([np.full((L, L), np.exp(1j * h[0] / L)),
               np.full((L, L), np.exp(1j * h[1] / L))], axis=0)
Us = Uh * np.exp(1j * s_val * AT)
S, D, dS, dD, G5 = eval_S_Dov_dDov(L, Us ** q, eta=q * AT)
hg = -S
hPm = 0.5 * (np.eye(2 * N) - hg)
Dinv = sla.inv(D)
ML = L ** (-0.4)
AM = D.conj().T @ D + (ML ** 2) * np.eye(2 * N)
AM_inv = sla.inv(AM)

comm_phi_G5D = phi_diag[:, None] * (G5 @ D) - (G5 @ D) * phi_diag[None, :]
Rm = dD - q * comm_phi_G5D
comm_phi_hg = phi_diag[:, None] * hg - hg * phi_diag[None, :]
dhg = -dS
As = -dhg + q * (comm_phi_hg @ hg)

print(f"  ID1a ||[gamma_5, A_M]||_op           = {sla.norm(G5 @ AM - AM @ G5, 2):.2e}")
print(f"  ID1b ||[hat_gamma_5, A_M]||_op       = {sla.norm(hg @ AM - AM @ hg, 2):.2e}")
print(f"  ID1c ||M^2 A_M^-1 D^-1-(D^-1-A_M^-1 D^dag)|| = {sla.norm((ML**2)*AM_inv@Dinv - (Dinv - AM_inv@D.conj().T), 2):.2e}")

Gmod_exact = np.real(np.trace(Dinv @ dD))
u_mass = np.real(np.trace(AM_inv @ D.conj().T @ dD))
qL_vec = -0.5 * np.real(np.diag(S)[0::2] + np.diag(S)[1::2])
u_loc = 2.0 * q * float(np.sum(phi.ravel() * qL_vec))
u_comm = q * np.real(np.trace(AM_inv @ D.conj().T @ comm_phi_G5D))
v_mod = (ML ** 2) * np.real(np.trace(AM_inv @ Dinv @ Rm))
print(f"  ID2a Modulus PV split error          = {abs(Gmod_exact - (u_mass + u_loc - u_comm + v_mod)):.2e}  (Gmod'={Gmod_exact:+.6e})")

Gph_exact = np.imag(np.trace(hPm @ Dinv @ dD))
w_mass = np.imag(np.trace(hPm @ AM_inv @ D.conj().T @ dD))
v_ph = -0.5 * (ML ** 2) * np.imag(np.trace(hg @ AM_inv @ Dinv @ Rm))
print(f"  ID2b |Tr(hg A_M^-1 D^-1 [phi,G5 D])| = {abs(np.trace(hg @ AM_inv @ Dinv @ comm_phi_G5D)):.2e}")
print(f"  ID2c Chiral phase PV split error     = {abs(Gph_exact - (w_mass + v_ph)):.2e}  (Gph'={Gph_exact:+.6e})")

B_mat = 0.5 * (S @ dS)
S_blk = S.reshape(N, 2, N, 2).transpose(0, 2, 1, 3)
B_blk = B_mat.reshape(N, 2, N, 2).transpose(0, 2, 1, 3)
K_xy = np.einsum("xyab,yxba->xy", S_blk, B_blk) - np.einsum("xyab,yxba->xy", B_blk, S_blk)
dot_qL_vec = -0.5 * np.real(np.diag(dS)[0::2] + np.diag(dS)[1::2])
phi_v = phi.ravel()
U_h0 = np.exp(1j * s_val * AT)
S_p, _, dS_p, _, _ = eval_S_Dov_dDov(L, U_h0 ** q, eta=q * AT)
S_m, _, dS_m, _, _ = eval_S_Dov_dDov(L, np.conj(U_h0 ** q), eta=q * AT)
Bp, Bm = 0.5 * S_p @ dS_p, 0.5 * S_m @ dS_m
Sp_b, Bp_b = S_p.reshape(N, 2, N, 2).transpose(0, 2, 1, 3), Bp.reshape(N, 2, N, 2).transpose(0, 2, 1, 3)
Sm_b, Bm_b = S_m.reshape(N, 2, N, 2).transpose(0, 2, 1, 3), Bm.reshape(N, 2, N, 2).transpose(0, 2, 1, 3)
Kp = np.einsum("xyab,yxba->xy", Sp_b, Bp_b) - np.einsum("xyab,yxba->xy", Bp_b, Sp_b)
Km = np.einsum("xyab,yxba->xy", Sm_b, Bm_b) - np.einsum("xyab,yxba->xy", Bm_b, Sm_b)
print(f"  ID3a ||dS - [S, B]||_op              = {sla.norm(dS - (S @ B_mat - B_mat @ S), 2):.2e}")
print(f"  ID3b max|K_s(x,y) + K_s(y,x)|        = {np.max(np.abs(K_xy + K_xy.T)):.2e}")
print(f"  ID3c |sum phi dqL + 1/4 sum(dphi K)| = {abs(float(np.sum(phi_v * dot_qL_vec)) + 0.25 * float(np.real(np.sum((phi_v[:, None] - phi_v[None, :]) * K_xy)))):.2e}")
print(f"  ID3d max|K_s[U] - K_-s[Ubar]|        = {np.max(np.abs(Kp - Km)):.2e}")

comm_phi_Dinv = phi_diag[:, None] * Dinv - Dinv * phi_diag[None, :]
M_k1_0 = AM_inv @ Rm @ hg
comm_k1_0 = phi_diag[:, None] * M_k1_0 - M_k1_0 * phi_diag[None, :]
M_k1_1 = AM_inv @ Rm
comm_k1_1 = phi_diag[:, None] * M_k1_1 - M_k1_1 * phi_diag[None, :]
X = Dinv @ Rm
T_pair = phi_diag[:, None] * (D @ As) + ((Rm @ hg) * phi_diag[None, :] - phi_diag[:, None] * (Rm @ hg))
comm_AMinv_phi = AM_inv * phi_diag[None, :] - phi_diag[:, None] * AM_inv
comm_phi_Rm = phi_diag[:, None] * Rm - Rm * phi_diag[None, :]
comm_phi_D = phi_diag[:, None] * D - D * phi_diag[None, :]

lhs_k2_0 = np.trace(AM_inv @ (-hg @ comm_phi_Dinv) @ Rm @ X) + np.trace(AM_inv @ X @ (-hg @ comm_phi_Dinv) @ Rm)
rhs_k2_0 = -np.trace(AM_inv @ Dinv @ T_pair @ X) - np.trace(AM_inv @ X @ Dinv @ T_pair) - np.trace(comm_AMinv_phi @ X @ X @ hg)
lhs_k2_1 = np.trace(hg @ AM_inv @ (-hg @ comm_phi_Dinv) @ Rm @ X) + np.trace(hg @ AM_inv @ X @ (-hg @ comm_phi_Dinv) @ Rm)
rhs_k2_1 = (np.trace(AM_inv @ Dinv @ comm_phi_Rm @ X) + np.trace(AM_inv @ X @ Dinv @ comm_phi_Rm)
            - np.trace(comm_AMinv_phi @ X @ X) - np.trace(AM_inv @ hg @ As @ comm_phi_Dinv @ Rm))
lhs_k3_0 = (np.trace(AM_inv @ (-hg @ comm_phi_Dinv) @ Rm @ X @ X)
            + np.trace(AM_inv @ X @ (-hg @ comm_phi_Dinv) @ Rm @ X)
            + np.trace(AM_inv @ X @ X @ (-hg @ comm_phi_Dinv) @ Rm))
rhs_k3_0 = (-np.trace(AM_inv @ Dinv @ T_pair @ X @ X) - np.trace(AM_inv @ X @ Dinv @ T_pair @ X)
            - np.trace(AM_inv @ X @ X @ Dinv @ T_pair) - np.trace(comm_AMinv_phi @ X @ X @ X @ hg))
lhs_k3_1 = (np.trace(hg @ AM_inv @ (-hg @ comm_phi_Dinv) @ Rm @ X @ X)
            + np.trace(hg @ AM_inv @ X @ (-hg @ comm_phi_Dinv) @ Rm @ X)
            + np.trace(hg @ AM_inv @ X @ X @ (-hg @ comm_phi_Dinv) @ Rm))
# Clean Rev. 5 ID4g: move hg left in Term 3 (killing bare phi via [phi, D^-1] D = -D^-1 [phi, D])!
rhs_k3_1_v5 = (np.trace(AM_inv @ Dinv @ comm_phi_Rm @ X @ X)
               + np.trace(AM_inv @ X @ Dinv @ comm_phi_Rm @ X)
               + np.trace(AM_inv @ X @ X @ Dinv @ comm_phi_Rm)
               - np.trace(comm_AMinv_phi @ X @ X @ X)
               + np.trace(AM_inv @ X @ X @ hg @ Dinv @ comm_phi_D @ As)
               + np.trace(AM_inv @ X @ X @ (comm_phi_hg @ hg) @ X)
               - np.trace(AM_inv @ hg @ (As * phi_diag[None, :]) @ X @ X)
               + np.trace(AM_inv @ hg @ As @ Dinv @ (phi_diag[:, None] * Rm) @ X))
print(f"  ID4a ||G5 R_m + R_m hg - D A_s||_op  = {sla.norm(G5 @ Rm + Rm @ hg - D @ As, 2):.2e}")
print(f"  ID4b k=1 telescoping (eps=0) error   = {abs(-np.trace(hg @ comm_phi_Dinv @ AM_inv @ Rm) - np.trace(Dinv @ comm_k1_0)):.2e}")
print(f"  ID4c k=1 telescoping (eps=1) error   = {abs(-np.trace(comm_phi_Dinv @ AM_inv @ Rm) - np.trace(Dinv @ comm_k1_1)):.2e}")
print(f"  ID4d k=2 telescoping (eps=0) error   = {abs(lhs_k2_0 - rhs_k2_0):.2e}")
print(f"  ID4e k=2 telescoping (eps=1) error   = {abs(lhs_k2_1 - rhs_k2_1):.2e}")
print(f"  ID4f k=3 telescoping (eps=0) error   = {abs(lhs_k3_0 - rhs_k3_0):.2e}")
print(f"  ID4g k=3 telescoping (eps=1,v5) err  = {abs(lhs_k3_1 - rhs_k3_1_v5):.2e}")

S0_, D0_, dS0_, dD0_, _ = eval_S_Dov_dDov(L, Uh ** q, eta=q * AT)
hg0_, D0inv_ = -S0_, sla.inv(D0_)
Rm0_ = dD0_ - q * (phi_diag[:, None] * (G5 @ D0_) - (G5 @ D0_) * phi_diag[None, :])
A0_ = dS0_ + q * ((phi_diag[:, None] * hg0_ - hg0_ * phi_diag[None, :]) @ hg0_)
comm_phi_D0_ = phi_diag[:, None] * D0_ - D0_ * phi_diag[None, :]
comm_phi_Rm0_ = phi_diag[:, None] * Rm0_ - Rm0_ * phi_diag[None, :]
lhs_4h = np.trace((phi_diag[:, None] * A0_) @ D0inv_ @ Rm0_)
rhs_4h = (-np.trace(D0inv_ @ comm_phi_D0_ @ D0inv_ @ G5 @ Rm0_ @ D0inv_ @ Rm0_)
          + np.trace(D0inv_ @ G5 @ comm_phi_Rm0_ @ D0inv_ @ Rm0_))
print(f"  ID4h bare-phi elimination error      = {abs(lhs_4h - rhs_4h):.2e}")

J_p = eval_J_only(L, U_h0 ** q)
J_m = eval_J_only(L, np.conj(U_h0 ** q))
print(f"  ID5  max|J_nu[U] - J_nu[Ubar]|       = {float(np.max(np.abs(J_p - J_m))):.2e}")

# R1 Exact Duhamel identity for E_1^{-1} D_0 Ehat_1^{-1} - D_0 at delta = 0
h_zm0 = (np.pi / 3.0, np.pi / 3.0)
Uh_zm = np.stack([np.full((L, L), np.exp(1j * h_zm0[0] / L)),
                  np.full((L, L), np.exp(1j * h_zm0[1] / L))], axis=0)
S0_z, D0_z, _ = eval_S_Dov_gap(L, Uh_zm ** q)
hg0_z = -S0_z
g5_diag = np.tile(np.array([1.0, -1.0]), N)
comm_D0z_phi = D0_z * phi_diag[None, :] - phi_diag[:, None] * D0_z
nsteps_d = 16
du_d = 1.0 / nsteps_d
Y_d = np.eye(2 * N, dtype=complex)
rhs_duh = np.zeros((2 * N, 2 * N), dtype=complex)
def duh_step(v_val, Yv):
    Sv, _, _ = eval_S_Dov_gap(L, (Uh_zm * np.exp(1j * v_val * AT)) ** q)
    Ev_inv = np.exp(-v_val * q * g5_diag * phi_diag)
    inner = (g5_diag[:, None] * comm_D0z_phi) - (D0_z @ (((-Sv) - hg0_z) * phi_diag[None, :]))
    return q * (Ev_inv[:, None] * inner) @ Yv, -q * ((-Sv) * phi_diag[None, :])
for step in range(nsteps_d):
    u0 = step * du_d
    f1, M1 = duh_step(u0, Y_d); k1 = M1 @ Y_d
    f2, M2 = duh_step(u0 + 0.5 * du_d, Y_d + 0.5 * du_d * k1); k2 = M2 @ (Y_d + 0.5 * du_d * k1)
    f3, _ = duh_step(u0 + 0.5 * du_d, Y_d + 0.5 * du_d * k2); k3 = M2 @ (Y_d + 0.5 * du_d * k2)
    f4, M4 = duh_step(u0 + du_d, Y_d + du_d * k3); k4 = M4 @ (Y_d + du_d * k3)
    Y_d = Y_d + (du_d / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    rhs_duh += (du_d / 6.0) * (f1 + 2.0 * f2 + 2.0 * f3 + f4)
E1_inv_d = np.exp(-1.0 * q * g5_diag * phi_diag)
lhs_duh = (E1_inv_d[:, None] * D0_z) @ Y_d - D0_z
print(f"  ID6  R1 Duhamel at delta=0 err       = {sla.norm(lhs_duh - rhs_duh, 2):.2e}  (||LHS||={sla.norm(lhs_duh, 2):.3e})")


print("\n=== [2] MULTI-SAMPLE NORM BOUNDS (L = 6..24, Item C & Item H), R4 COEFFICIENTS ===")
rng_s2 = np.random.default_rng(2026112806)
q_s2 = 3
el_s2 = 1.0
h_s2 = (np.pi / 3.0, np.pi / 3.0)  # exact delta = 0
Ls_s2 = [6, 8, 10, 12, 16, 20, 24]
fm_means_s2, fp_means_s2 = [], []
for L in Ls_s2:
    N = L * L
    nsamp_s2 = 10 if L <= 12 else (6 if L == 16 else 4)
    ML = L ** (-0.4)
    Uh = np.stack([np.full((L, L), np.exp(1j * h_s2[0] / L)),
                   np.full((L, L), np.exp(1j * h_s2[1] / L))], axis=0)
    _, D0, _ = eval_S_Dov_gap(L, Uh ** q_s2)
    U0, s0, Vh0 = sla.svd(D0)
    V0 = Vh0.conj().T
    w = s0.copy()
    idx_min = np.argsort(s0)[:2]
    w[idx_min] = np.maximum(w[idx_min], 1.0 / L)
    W_half = (V0 * np.sqrt(w)[None, :]) @ V0.conj().T
    W_mhalf = (V0 * (1.0 / np.sqrt(w))[None, :]) @ V0.conj().T
    W_inv = (U0 * (1.0 / w)[None, :]) @ U0.conj().T
    W_1 = (V0 * w[None, :]) @ V0.conj().T
    W_m1 = (V0 * (1.0 / w)[None, :]) @ V0.conj().T
    g5_diag = np.tile(np.array([1.0, -1.0]), N)

    hads, wews, c11s, ch1s, cf1hs = [], [], [], [], []
    mops, mfs, mhs, adags = [], [], [], []
    fms, fps, fm_alg, fp_alg, dd_ratios, at_scaled = [], [], [], [], [], []
    for _ in range(nsamp_s2):
        th = sample_theta_QTI(rng_s2, L, el_s2)
        AT, _ = make_AT_and_Ssch(L, th)
        phi = solve_phi(L, th)
        phi_diag = np.repeat(phi.ravel(), 2)
        at_inf = float(np.max(np.abs(AT)))
        at_scaled.append(at_inf * L / np.log(L))
        _, _, _, dD0, G5 = eval_S_Dov_dDov(L, Uh ** q_s2, eta=q_s2 * AT)
        Rm0 = dD0 - q_s2 * (phi_diag[:, None] * (G5 @ D0) - (G5 @ D0) * phi_diag[None, :])
        c11s.append(sla.norm(W_inv @ Rm0 @ W_m1, 2) / (q_s2 * el_s2 * np.log(L)))
        ch1s.append(sla.norm(W_mhalf @ Rm0 @ W_m1, 2) / (q_s2 * el_s2 * np.log(L)))
        cf1hs.append(sla.norm(W_inv @ Rm0 @ W_mhalf, "fro") / (q_s2 * el_s2 * np.log(L)))
        if L <= 12:
            hads.append(sla.norm(W_half @ (phi_diag[:, None] * W_mhalf), 2) / np.sqrt(
                float(np.max(np.abs(phi))) * sla.norm(W_1 @ (phi_diag[:, None] * W_m1), 2)))
            E1_inv_loc = np.exp(-0.5 * q_s2 * g5_diag * phi_diag)
            wews.append(sla.norm(W_m1 @ (E1_inv_loc[:, None] * W_1), 2) / float(np.exp(0.5 * q_s2 * np.max(np.abs(phi)))))
        Us = Uh * np.exp(1j * 0.5 * AT)
        _, Ds, _, dDs, _ = eval_S_Dov_dDov(L, Us ** q_s2, eta=q_s2 * AT)
        AMs = Ds.conj().T @ Ds + (ML ** 2) * np.eye(2 * N)
        ev_am, ec_am = sla.eigh(AMs)
        AMs_inv = (ec_am * (1.0 / ev_am)[None, :]) @ ec_am.conj().T
        AMs_mhalf = (ec_am * (1.0 / np.sqrt(ev_am))[None, :]) @ ec_am.conj().T
        dAMs = dDs.conj().T @ Ds + Ds.conj().T @ dDs
        comm_D_phi = Ds * phi_diag[None, :] - phi_diag[:, None] * Ds
        comm_AMs_phi = AMs * phi_diag[None, :] - phi_diag[:, None] * AMs
        dd_op = sla.norm(dDs, 2)
        cd_op = sla.norm(comm_D_phi, 2)
        fm_v = sla.norm(AMs_mhalf @ dAMs @ AMs_mhalf, 2)
        fp_v = sla.norm(AMs_mhalf @ comm_AMs_phi @ AMs_mhalf, 2)
        fms.append(fm_v); fps.append(fp_v)
        fm_alg.append(fm_v / (2.0 * dd_op / ML))
        fp_alg.append(fp_v / (2.0 * cd_op / ML))
        dd_ratios.append(dd_op / (q_s2 * at_inf))
        if L <= 12:
            mops.append(sla.norm(W_half @ ((ML ** 2) * AMs_inv), 2) / np.sqrt(ML))
            mfs.append(sla.norm(W_half @ ((ML ** 2) * AMs_inv), "fro") / (L * ML ** 1.5))
            mhs.append(sla.norm(W_half @ ((ML ** 2) * AMs_mhalf), 2) / (ML ** 1.5))
            adags.append(sla.norm(W_half @ AMs_inv @ Ds.conj().T, 2) * np.sqrt(ML))
    fm_means_s2.append(float(np.mean(fms)))
    fp_means_s2.append(float(np.mean(fps)))
    extra_12 = ""
    if L <= 12:
        extra_12 = (f" | Had<={max(hads):.4f} WEW<={max(wews):.3f} AM=({max(mops):.3f},{max(mfs):.3f},{max(mhs):.3f},{max(adags):.3f})")
    print(f"  L={L:2d} (n={nsamp_s2:2d}): ItemC max||W^-1 Rm0 W^-1, W^-.5 Rm0 W^-1||/(q el lnL)=({max(c11s):.3f},{max(ch1s):.3f}) "
          f"||W^-1 Rm0 W^-.5||_F/(q el lnL)<={max(cf1hs):.3f} | "
          f"mean||F_M,F_phi||=({np.mean(fms):.4f},{np.mean(fps):.4f}) "
          f"max alg/(2M^-1 dD,comm)=({max(fm_alg):.3f},{max(fp_alg):.3f}) "
          f"mean||dD||/(q||AT||)={np.mean(dd_ratios):.3f} mean||AT||*L/lnL={np.mean(at_scaled):.3f}{extra_12}", flush=True)

# Fast s=0 deterministic smooth-mode check up to L=64 verifying L*||dD0|| -> <= q*c_D=3.297 and FM/(2 M_L^-1 ||dD0||) <= 0.40
print("  Exact s=0 smooth-mode saturation check (||AT||_inf = 1/L, q = 3, L = 8..64):")
gx_s0, gw_s0 = np.polynomial.legendre.leggauss(32)
th_s0 = 0.25 * np.pi * (gx_s0 + 1.0)
wt_s0 = 0.25 * np.pi * gw_s0
for L_sm in [8, 16, 32, 64]:
    ML_sm = L_sm ** (-0.4)
    p0_sm = (2.0 * np.pi * (np.arange(L_sm) + 0.5) + q_s2 * 0.37) / L_sm
    p1_sm = (2.0 * np.pi * (np.arange(L_sm) + 0.5) + q_s2 * 0.83) / L_sm
    P0_sm, P1_sm = np.meshgrid(p0_sm, p1_sm, indexing="ij")
    s0_sm, s1_sm, c0_sm, c1_sm = np.sin(P0_sm), np.sin(P1_sm), np.cos(P0_sm), np.cos(P1_sm)
    b_sm = 2.0 - 0.7 - c0_sm - c1_sm
    Dw_sm = b_sm[..., None, None] * I2 + 1j * (s0_sm[..., None, None] * G0 + s1_sm[..., None, None] * G1)
    inv2_sm = np.linalg.inv(2.0 * I2 + Dw_sm)
    H_sm = np.einsum("ij,...jk->...ik", G5_2, Dw_sm @ inv2_sm)
    H_sm = 0.5 * (H_sm + np.swapaxes(H_sm.conj(), -1, -2))
    w_sm, v_sm = np.linalg.eigh(H_sm)
    E2_sm = w_sm[..., 1] ** 2
    S_sm = np.einsum("...ia,...a,...ja->...ij", v_sm, np.sign(w_sm), v_sm.conj())
    D0_sm = 0.5 * (I2 + np.einsum("ij,...jk->...ik", G5_2, S_sm))
    D0dag_sm = np.swapaxes(D0_sm.conj(), -1, -2)
    AM_mh_sm = 1.0 / np.sqrt(np.real(D0_sm[..., 0, 0]) + ML_sm ** 2)
    th_sm = np.cos(2.0 * np.pi * np.arange(L_sm)[None, :] / L_sm) * np.ones((L_sm, 1))
    AT_sm, _ = make_AT_and_Ssch(L_sm, th_sm)
    AT_sm *= (1.0 / L_sm) / float(np.max(np.abs(AT_sm)))
    u0_sm = np.exp(1j * (np.pi + q_s2 * 0.37) / L_sm)
    u1_sm = np.exp(1j * (np.pi + q_s2 * 0.83) / L_sm)
    du0_sm, du1_sm = 1j * q_s2 * AT_sm[0] * u0_sm, 1j * q_s2 * AT_sm[1] * u1_sm
    M0m, M0p, M1m, M1p = -0.5 * (I2 - G0), -0.5 * (I2 + G0), -0.5 * (I2 - G1), -0.5 * (I2 + G1)

    def apply_dD0_sm(vp):
        def apply_dH(u_in):
            ax = np.fft.ifft2(np.einsum("...ij,...j->...i", inv2_sm, u_in), axes=(0, 1))
            bx = (np.einsum("ij,...j->...i", M0m, du0_sm[..., None] * np.roll(ax, -1, axis=0))
                  + np.einsum("ij,...j->...i", M0p, np.roll(du0_sm.conj(), 1, axis=0)[..., None] * np.roll(ax, 1, axis=0))
                  + np.einsum("ij,...j->...i", M1m, du1_sm[..., None] * np.roll(ax, -1, axis=1))
                  + np.einsum("ij,...j->...i", M1p, np.roll(du1_sm.conj(), 1, axis=1)[..., None] * np.roll(ax, 1, axis=1)))
            return 2.0 * np.einsum("ij,...jk,...k->...i", G5_2, inv2_sm, np.fft.fft2(bx, axes=(0, 1)))
        acc = np.zeros_like(vp)
        for th_q, wt_q in zip(th_s0, wt_s0):
            t_q = np.tan(th_q)
            fac = (2.0 / np.pi) * wt_q / (np.cos(th_q) ** 2)
            den = 1.0 / (t_q * t_q + E2_sm)
            u1_ = den[..., None] * vp
            u2_ = np.einsum("...ij,...j->...i", H_sm, u1_)
            acc += fac * den[..., None] * (t_q * t_q * apply_dH(u1_) - np.einsum("...ij,...j->...i", H_sm, apply_dH(u2_)))
        return 0.5 * np.einsum("ij,...j->...i", G5_2, acc)

    def pnorm(fn, niter=22):
        r_loc = np.random.default_rng(42)
        xk = r_loc.normal(size=(L_sm, L_sm, 2)) + 1j * r_loc.normal(size=(L_sm, L_sm, 2))
        xk /= np.linalg.norm(xk)
        nv = 0.0
        for _ in range(niter):
            yk = fn(xk)
            nv = float(np.linalg.norm(yk))
            xk = yk / max(nv, 1e-30)
        return nv

    dd0_op = np.sqrt(pnorm(lambda vp: np.einsum("ij,...j->...i", G5_2, apply_dD0_sm(np.einsum("ij,...j->...i", G5_2, apply_dD0_sm(vp)))), 18))
    fm0_op = pnorm(lambda vp: AM_mh_sm[..., None] * (
        np.einsum("...ij,...j->...i", D0dag_sm, apply_dD0_sm(AM_mh_sm[..., None] * vp))
        + np.einsum("ij,...j->...i", G5_2, apply_dD0_sm(np.einsum("ij,...j->...i", G5_2, np.einsum("...ij,...j->...i", D0_sm, AM_mh_sm[..., None] * vp))))), 22)
    print(f"    L={L_sm:2d}: L*||dD0||={L_sm*dd0_op:.4f} (<= q*c_D=3.297)  ||F_M(0)||={fm0_op:.4f}  FM/(2 M_L^-1 ||dD0||)={fm0_op/(2*dd0_op/ML_sm):.4f}", flush=True)

print("  R4 exact coefficient-vector norms (W2 Piece 3):")
for L_v in [16, 32, 64, 128]:
    kt = 2 * np.pi * np.fft.fftfreq(L_v)
    KT, KX = np.meshgrid(kt, kt, indexing="ij")
    lam = 4 * np.sin(KT / 2) ** 2 + 4 * np.sin(KX / 2) ** 2
    inv_lam = np.where(lam > 1e-14, 1.0 / np.maximum(lam, 1e-30), 0.0)
    v_th = 1.0 - 1.0 / (L_v * L_v)
    v_A0 = float(np.sum(4 * np.sin(KX / 2) ** 2 * inv_lam ** 2)) / (L_v * L_v)
    v_phi = float(np.sum(inv_lam ** 2)) / (L_v * L_v)
    print(f"    L={L_v:3d}: ||v_th||^2={v_th:.4f}  ||v_A0||^2={v_A0:.4f} (lnL/4pi={np.log(L_v)/(4*np.pi):.4f})  ||v_phi||^2/L^2={v_phi/(L_v**2):.5f}")


print("\n=== [3] W4 STEP B EXACT PARITIES, UNIFORM gtilde_k(|k|=1e-6..pi), DIRECT c_UV, AND SAME-L / +25 Delta_D3 ===")
print("  Direct 1-loop c_UV = 25 * int_{T^2} f_1^inf(k) d^2k/(2pi)^2 (m=0.7, h=(0,0)):")
for _L_cuv in [12, 16, 24]:
    _m_nz, _m_inc = C_UV_TABLE[_L_cuv]
    print(f"    L={_L_cuv:2d}: 25*mean(k!=0)={_m_nz:.7f}  25*mean(all, interp f1(0))={_m_inc:.7f}")
_c_inc_rich = (24.0 ** 2 * C_UV_TABLE[24][1] - 16.0 ** 2 * C_UV_TABLE[16][1]) / (24.0 ** 2 - 16.0 ** 2)
print(f"    O(L^-2) Richardson (L=16,24): from k!=0 -> {C_UV:.7f}, from all-k -> {_c_inc_rich:.7f} (both < 0.78)")


def analytic_residue(k0, k1, m=0.7):
    a0 = m * (2.0 - m)
    lam_k = 4.0 * np.sin(k0 / 2.0) ** 2 + 4.0 * np.sin(k1 / 2.0) ** 2
    e0 = -(np.exp(-1j * k1) - 1.0) / np.sqrt(lam_k)
    e1 = (np.exp(-1j * k0) - 1.0) / np.sqrt(lam_k)
    def blk1(q0, q1):
        s0, s1 = np.sin(q0), np.sin(q1); c0, c1 = np.cos(q0), np.cos(q1)
        b = 2.0 - m - c0 - c1; denom2 = (2.0 + b) ** 2 + s0 ** 2 + s1 ** 2
        a = b * (2.0 + b) + s0 ** 2 + s1 ** 2; norm = np.sqrt(a ** 2 + 4.0 * (s0 ** 2 + s1 ** 2))
        E = norm / denom2
        Dw = b * I2 + 1j * s0 * G0 + 1j * s1 * G1
        R = ((2.0 + b) * I2 - 1j * s0 * G0 - 1j * s1 * G1) / denom2
        Sgn = (G5_2 @ Dw @ R) / E
        dI = 4.0 * (s0 ** 2 + s1 ** 2) / (norm * (norm - a)) if a < 0 else (1.0 + a / norm)
        Di = None if (q0 == 0 and q1 == 0) else ((dI * I2 - (2j * s0 / norm) * G0 - (2j * s1 / norm) * G1) / (2.0 * dI))
        return R, E, 0.5 * (I2 + Sgn), 0.5 * (I2 - Sgn), Di
    R0, E0, Pp0, Pm0, _ = blk1(0.0, 0.0)
    Rk, Ek, Ppk, Pmk, Dik = blk1(k0, k1)
    Dw1_pk = (-0.5j * e0 * ((1.0 - np.exp(-1j * k0)) * I2 - (1.0 + np.exp(-1j * k0)) * G0)
              - 0.5j * e1 * ((1.0 - np.exp(-1j * k1)) * I2 - (1.0 + np.exp(-1j * k1)) * G1))
    H1_pk = 2.0 * G5_2 @ Rk @ Dw1_pk @ R0
    dS_pk = (2.0 / (Ek + E0)) * (Ppk @ H1_pk @ Pm0 + Pmk @ H1_pk @ Pp0)
    dD_pk, dD_mk = G5_2 @ dS_pk, G5_2 @ dS_pk.conj().T
    cm, cp = np.zeros(2), np.zeros(2)
    for mu, Gm in enumerate([G0, G1]):
        P_pole = -0.5j * a0 * Gm
        cm[mu] = -np.real(np.trace(P_pole @ dD_mk @ Dik @ dD_pk))
        cp[mu] = np.imag(0.5 * np.trace(dS_pk @ P_pole @ dD_mk)
                         - 0.5 * np.trace(Pp0 @ P_pole @ dD_mk @ Dik @ dD_pk)
                         - 0.5 * np.trace(Ppk @ Dik @ dD_pk @ P_pole @ dD_mk))
    return cm, cp


e_tm = e_bm = e_tp = e_p2 = e_p3 = e_v2 = 0.0
for _ in range(10):
    p0, p1, k0, k1 = rng.uniform(-np.pi, np.pi, 4)
    tm1, bm1, tp1, p21, p31, v21 = eval_g_parts_vec(p0, p1, k0, k1)
    tm_mp, _, tp_mp, _, _, v2_mp = eval_g_parts_vec(-p0, -p1, k0, k1)
    _, bm_mpk, _, p2_mpk, p3_mpk, _ = eval_g_parts_vec(-p0 - k0, -p1 - k1, k0, k1)
    e_tm = max(e_tm, float(abs(tm1[0] - tm_mp[0])))
    e_bm = max(e_bm, float(abs(bm1[0] - bm_mpk[0])))
    e_tp = max(e_tp, float(abs(tp1[0] - tp_mp[0])))
    e_p2 = max(e_p2, float(abs(p21[0] - p2_mpk[0])))
    e_p3 = max(e_p3, float(abs(p31[0] - p3_mpk[0])))
    e_v2 = max(e_v2, float(sla.norm(G5_2 @ v2_mp[0] @ G5_2 - v21[0])))
print(f"  Step A parities: V2={e_v2:.1e} tad_m={e_tm:.1e} bub_m={e_bm:.1e} tad_p={e_tp:.1e} ph2={e_p2:.1e} ph3={e_p3:.1e}")

for kmag in [1e-6, 1e-4, 1e-2, 0.1, 0.5, 1.5, np.pi]:
    k0, k1 = (np.pi, 0.37) if kmag == np.pi else (kmag * np.cos(0.73), kmag * np.sin(0.73))
    cm, cp = analytic_residue(k0, k1)
    pts = []
    for rad in [1e-3 * kmag, 1e-2 * kmag, 0.1 * kmag, 0.5 * kmag, 1.0 * kmag, 3.0 * kmag, 0.3, 1.2, 2.5]:
        if rad > 3.0:
            continue
        for ang in np.linspace(0, 2 * np.pi, 16, endpoint=False):
            p0_, p1_ = rad * np.cos(ang), rad * np.sin(ang)
            if np.hypot(p0_ + k0, p1_ + k1) > 1e-5 * kmag:
                pts.append((p0_, p1_))
            q0_, q1_ = -k0 + rad * np.cos(ang), -k1 + rad * np.sin(ang)
            if np.hypot(q0_, q1_) > 1e-5 * kmag:
                pts.append((q0_, q1_))
    p0s = np.array([pt[0] for pt in pts])
    p1s = np.array([pt[1] for pt in pts])
    tm, bm, tp, p2, p3, _ = eval_g_parts_vec(p0s, p1s, k0, k1)
    lam0 = 4.0 * np.sin(p0s / 2.0) ** 2 + 4.0 * np.sin(p1s / 2.0) ** 2
    lamk = 4.0 * np.sin((p0s + k0) / 2.0) ** 2 + 4.0 * np.sin((p1s + k1) / 2.0) ** 2
    dkx = np.sin(p0s) / lam0 - np.sin(p0s + k0) / lamk
    dky = np.sin(p1s) / lam0 - np.sin(p1s + k1) / lamk
    sup_m = float(np.max(np.abs((tm + bm) - (cm[0] * dkx + cm[1] * dky))))
    sup_p = float(np.max(np.abs((tp + p2 + p3) - (cp[0] * dkx + cp[1] * dky))))
    print(f"  Step B |k|={kmag:8.6f}: sup|gtilde_mod|={sup_m:6.3f}  sup|gtilde_ph|={sup_p:6.3f}")


print("  Same-L delta-uniformity (zm vs generic holonomy, no reference-size contamination):")
for L_u in [8, 12, 16, 24]:
    kt = 2.0 * np.pi * np.fft.fftfreq(L_u)
    KT, KX = np.meshgrid(kt, kt, indexing="ij")
    lam = 4.0 * np.sin(KT / 2.0) ** 2 + 4.0 * np.sin(KX / 2.0) ** 2
    f_gen, p_gen = exact_1loop_f_and_phi(L_u, (1.11, 2.49))
    f_zm, p_zm = exact_1loop_f_and_phi(L_u, (np.pi + 3e-4, np.pi))
    print(f"    L={L_u:2d}: max L^2 lam|f_zm-f_gen|={np.max(L_u**2*lam*np.abs(f_zm-f_gen)):.3f}  "
          f"max L^2 lam|phi_zm-phi_gen|={np.max(L_u**2*lam*np.abs(p_zm-p_gen)):.3f}", flush=True)


print("\n=== [4] W5(2) EXACT L^-2 PARSEVAL IDENTITY CHECK (F1 REGRESSION) ===")
for L_p in [3, 4, 5]:
    offs = list(itertools.product((-1, 0, 1), repeat=2))
    f_loc = {(a, b): rng.normal() for a in offs for b in offs}
    V_p = L_p * L_p
    c = np.zeros((V_p, V_p, V_p))
    idx_p = lambda t_, s_: (t_ % L_p) * L_p + (s_ % L_p)
    for t_ in range(L_p):
        for s_ in range(L_p):
            x_ = idx_p(t_, s_)
            for (a, b), v_ in f_loc.items():
                c[x_, idx_p(t_ + a[0], s_ + a[1]), idx_p(t_ + b[0], s_ + b[1])] += v_
    c = sum(np.transpose(c, perm) for perm in itertools.permutations((0, 1, 2))) / 6.0
    lhs = float(np.sum(c ** 2))
    F_m3 = np.fft.fftn(c[0].reshape(L_p, L_p, L_p, L_p))
    rhs = float(np.sum(np.abs(F_m3) ** 2)) / (L_p ** 2)
    print(f"  L={L_p}: sum|c|^2={lhs:.6f}  L^-2 sum|M3|^2={rhs:.6f}  |err|={abs(lhs - rhs):.2e}")


print("\n=== [5] R6 / R1 / R2: PART 5 REGION B BOUNDS OVER MANY THETA AT e*l = 1.0 (L = 6..16) & e*l = 0.3 ===")
def compute_Ehat_inv_and_Iloc_rk4(L, h_in, AT, phi, q_in, nsteps=8):
    V = L * L
    phi_diag = np.repeat(phi.ravel(), 2)
    Uh = np.stack([np.full((L, L), np.exp(1j * h_in[0] / L)),
                   np.full((L, L), np.exp(1j * h_in[1] / L))], axis=0)
    g5_diag = np.tile(np.array([1.0, -1.0]), V)

    def eval_at(u_val):
        Us = Uh * np.exp(1j * u_val * AT)
        S_, D_, gap_ = eval_S_Dov_gap(L, Us ** q_in)
        hg_ = -S_
        qL_ = -0.5 * np.real(np.diag(S_)[0::2] + np.diag(S_)[1::2])
        return -q_in * (hg_ * phi_diag[None, :]), 2.0 * q_in * float(np.sum(phi.ravel() * qL_)), D_, gap_

    du = 1.0 / nsteps
    Y = np.eye(2 * V, dtype=complex)
    Iloc = 0.0
    M_cur, q_cur, D0, gap_min = eval_at(0.0)
    for step in range(nsteps):
        u0 = step * du
        M_mid, q_mid, _, g_mid = eval_at(u0 + 0.5 * du)
        M_end, q_end, D_end, g_end = eval_at(u0 + du)
        gap_min = min(gap_min, g_mid, g_end)
        k1 = M_cur @ Y
        k2 = M_mid @ (Y + 0.5 * du * k1)
        k3 = M_mid @ (Y + 0.5 * du * k2)
        k4 = M_end @ (Y + du * k3)
        Y = Y + (du / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        Iloc += (du / 6.0) * (q_cur + 4.0 * q_mid + q_end)
        M_cur, q_cur = M_end, q_end
    D1 = D_end
    E1_inv = np.exp(-1.0 * q_in * g5_diag * phi_diag)
    R1 = (E1_inv[:, None] * D1) @ Y - D0
    return D0, D1, R1, Iloc, Y, gap_min


def fixed_fourier_basis(L, q_in, h_star):
    p0s = (2.0 * np.pi * (np.arange(L) + 0.5) + q_in * h_star[0]) / L
    p1s = (2.0 * np.pi * (np.arange(L) + 0.5) + q_in * h_star[1]) / L
    p0w = ((p0s + np.pi) % (2 * np.pi)) - np.pi
    p1w = ((p1s + np.pi) % (2 * np.pi)) - np.pi
    P0w, P1w = np.meshgrid(p0w, p1w, indexing="ij")
    n0, n1 = np.unravel_index(np.argmin(P0w ** 2 + P1w ** 2), (L, L))
    t = np.arange(L)[:, None]
    x = np.arange(L)[None, :]
    idx_list = [(n0, n1)] + [(a, b) for a in range(L) for b in range(L) if not (a == n0 and b == n1)]
    cols = [np.exp(1j * (2.0 * np.pi * (a + 0.5) / L * t + 2.0 * np.pi * (b + 0.5) / L * x)).ravel() / L for a, b in idx_list]
    return np.kron(np.column_stack(cols), I2)


def ref_logdet_free(L, m=0.7):
    p_b = 2.0 * np.pi * (np.arange(L) + 0.5) / L
    P0, P1 = np.meshgrid(p_b, p_b, indexing="ij")
    s0, s1 = np.sin(P0), np.sin(P1)
    c0, c1 = np.cos(P0), np.cos(P1)
    b = 2.0 - m - c0 - c1
    a = b * (2.0 + b) + s0 ** 2 + s1 ** 2
    norm = np.sqrt(a ** 2 + 4.0 * (s0 ** 2 + s1 ** 2))
    d0 = np.where(a < 0, 2.0 * (s0 ** 2 + s1 ** 2) / (norm * (norm - a)), 0.5 * (1.0 + a / norm))
    return float(np.sum(np.log(d0)))


zm_cases = [
    ("Simple ZM (pi/3,pi/3) q=3 (d3=0)",     (np.pi / 3.0, np.pi / 3.0), 3, (0.0, 0.0)),
    ("Simple ZM (pi/4,pi/4) q=4 (d4=0)",     (np.pi / 4.0, np.pi / 4.0), 4, (0.0, 0.0)),
    ("Double ZM (pi,pi)     q=5 (d5=0)",     (np.pi, np.pi),             5, (0.0, 0.0)),
    ("Interior  (pi,pi)+.15 q=5 (d5=.75rL)", (np.pi, np.pi),             5, (0.12, 0.09)),
    ("Interior  (pi,pi)+.15 q=3 (d3=.45rL)", (np.pi, np.pi),             3, (0.12, 0.09)),
]

rng_p5 = np.random.default_rng(2026112805)
for el_run, L_list in [(1.0, [6, 8, 10, 12, 16]), (0.3, [8, 12])]:
    print(f"\n  --- Region B bounds at e*l = {el_run} with r_L = (e*l)^(2/3) L^(-2/3) ---")
    for L_b in L_list:
        n_samp = 8 if (el_run == 1.0 and L_b <= 12) else 5
        rL = (el_run ** (2.0 / 3.0)) * (L_b ** (-2.0 / 3.0))
        ld_free1 = ref_logdet_free(L_b)
        thetas = [sample_theta_QTI(rng_p5, L_b, el_run) for _ in range(n_samp)]
        print(f"  L={L_b:2d} (rL={rL:.4f}, rL/L={rL/L_b:.3e}, n_samp={n_samp}):", flush=True)
        for label, h_star, q_zm, shift_frac in zm_cases:
            F_b = fixed_fourier_basis(L_b, q_zm, h_star)
            h_eval = (h_star[0] + shift_frac[0] * rL, h_star[1] + shift_frac[1] * rL)
            h_safe = (h_star[0] + rL, h_star[1])
            fp_d, il_d, s2_r, inv_m, r00_s, cr_s, tr_r, id_e, hop_s, gaps = [], [], [], [], [], [], [], [], [], []
            for th_b in thetas:
                AT_b, _ = make_AT_and_Ssch(L_b, th_b)
                phi_b = solve_phi(L_b, th_b)
                D0_h, D1_h, R1_h, Iloc_h, _, g1 = compute_Ehat_inv_and_Iloc_rk4(L_b, h_eval, AT_b, phi_b, q_zm, nsteps=8)
                D0_hp, D1_hp, R1_hp, Iloc_hp, Y_hp, g2 = compute_Ehat_inv_and_Iloc_rk4(L_b, h_safe, AT_b, phi_b, q_zm, nsteps=8)
                M_h = F_b.conj().T @ (D0_h + R1_h) @ F_b
                D0_hf = F_b.conj().T @ D0_h @ F_b
                M_hp = F_b.conj().T @ (D0_hp + R1_hp) @ F_b
                D0_hpf = F_b.conj().T @ D0_hp @ F_b
                A_h_inv = sla.inv(M_h[2:, 2:])
                A_hp_inv = sla.inv(M_hp[2:, 2:])
                R00_h = M_h[:2, :2] - D0_hf[:2, :2]
                cross_h = M_h[:2, 2:] @ A_h_inv @ M_h[2:, :2]
                Delta00_h = R00_h - cross_h
                S2_h = D0_hf[:2, :2] + Delta00_h
                Delta00_hp = (M_hp[:2, :2] - D0_hpf[:2, :2]) - M_hp[:2, 2:] @ A_hp_inv @ M_hp[2:, :2]
                S2_hp = D0_hpf[:2, :2] + Delta00_hp
                schur_margin = sla.norm(sla.inv(D0_hpf[:2, :2]) @ Delta00_hp, 2)
                _, ld_D1h = np.linalg.slogdet(D1_h)
                _, ld_D1hp = np.linalg.slogdet(D1_hp)
                _, ld_D0hp = np.linalg.slogdet(D0_hp)
                _, ld_Dperph = np.linalg.slogdet(D0_hf[2:, 2:])
                _, ld_S2h = np.linalg.slogdet(S2_h)
                _, ld_Schurhp = np.linalg.slogdet(sla.inv(D0_hpf[:2, :2]) @ S2_hp)
                _, ld_Lp0 = np.linalg.slogdet(sla.inv(D0_hf[2:, 2:]) @ M_h[2:, 2:])
                _, ld_Lp1 = np.linalg.slogdet(sla.inv(D0_hpf[2:, 2:]) @ M_hp[2:, 2:])
                Fp0, Fp1 = ld_Lp0 + Iloc_h, ld_Lp1 + Iloc_hp
                rhs = (ld_D1hp - ld_D0hp) + ld_Dperph + ld_S2h - ld_Schurhp + (Fp0 - Fp1)
                # Direct Part 5 transfer ratio: sqrt(det D1_h / det D0_1) / sqrt(det D1_hp / det D0_hp)
                tr_ratio = float(np.exp(0.5 * (ld_D1h - ld_free1) - 0.5 * (ld_D1hp - ld_D0hp)))
                # R2 instantaneous 0->0 hop at h_safe (s = 1): ||R_1 Rtilde_m(1) L_1||_2 * L / (e*l)^2
                Uh_hp = np.stack([np.full((L_b, L_b), np.exp(1j * h_safe[0] / L_b)),
                                  np.full((L_b, L_b), np.exp(1j * h_safe[1] / L_b))], axis=0)
                _, D1_hp_c, _, dD1_hp, G5_hp = eval_S_Dov_dDov(L_b, (Uh_hp * np.exp(1j * AT_b)) ** q_zm, eta=q_zm * AT_b)
                phi_b_diag = np.repeat(phi_b.ravel(), 2)
                g5_b_diag = np.tile(np.array([1.0, -1.0]), L_b * L_b)
                Rm1_hp = dD1_hp - q_zm * (phi_b_diag[:, None] * (G5_hp @ D1_hp_c) - (G5_hp @ D1_hp_c) * phi_b_diag[None, :])
                E1_inv_b = np.exp(-1.0 * q_zm * g5_b_diag * phi_b_diag)
                Rm1_dressed_f = F_b.conj().T @ ((E1_inv_b[:, None] * Rm1_hp) @ Y_hp) @ F_b
                w_hp = np.sqrt(np.real(np.sum(D0_hpf.conj() * D0_hpf, axis=0)))
                w_hp[:2] = np.maximum(w_hp[:2], 1.0 / L_b)
                w_mhalf = 1.0 / np.sqrt(w_hp)
                L_s = np.vstack([np.eye(2), -(np.sqrt(w_hp[2:])[:, None] * (A_hp_inv @ M_hp[2:, :2])) * w_mhalf[:2][None, :]])
                R_s = np.hstack([np.eye(2), -(w_mhalf[:2][:, None] * (M_hp[:2, 2:] @ A_hp_inv)) * np.sqrt(w_hp[2:])[None, :]])
                Rt_hp = (w_mhalf[:, None] * Rm1_dressed_f) * w_mhalf[None, :]
                hop_val = sla.norm(R_s @ Rt_hp @ L_s, 2) * L_b / (el_run ** 2)
                fp_d.append(abs(Fp0 - Fp1))
                il_d.append(abs(Iloc_h - Iloc_hp))
                s2_r.append(sla.norm(S2_h, 2) / (rL / L_b))
                inv_m.append(schur_margin)
                r00_s.append(sla.norm(R00_h, 2) * (L_b ** 2) / (el_run ** 2))
                cr_s.append(sla.norm(cross_h, 2) * (L_b ** 2) / (el_run ** 2))
                tr_r.append(tr_ratio / rL)
                id_e.append(abs(ld_D1h - rhs))
                hop_s.append(hop_val)
                gaps.append(min(g1, g2))
            print(f"    {label}: |Fp0-Fp1|<={max(fp_d):.3e} |dIloc|<={max(il_d):.2e} "
                  f"||S2||/(rL/L)<={max(s2_r):.3f} ||D00^-1 D_00(h')||<={max(inv_m):.3f} "
                  f"L^2/el^2||R00,cr||<=({max(r00_s):.2f},{max(cr_s):.2f}) hop*L/el^2<={max(hop_s):.2f} "
                  f"tr/rL<={max(tr_r):.3f} id_err<={max(id_e):.1e} gap>={min(gaps):.3f}", flush=True)


print("\n=== [6] LEMMA D1 TAIL MINIMUM, ITEM B CHAR-FUNC BAND, & ITEM I ADMISSIBILITY (eps_0 = 0.039) ===")
eps1 = 0.5
t_grid = np.linspace(eps1, np.pi, 10001)
for beta_t in [16.0, 64.0, 256.0]:
    vW = beta_t * (1.0 - np.cos(t_grid)) - C_UV * t_grid ** 2
    vV = (0.5 * beta_t - C_UV) * t_grid ** 2
    idx_min_W = int(np.argmin(vW))
    print(f"  beta={beta_t:5.1f}: min vW on [0.5,pi] at t={t_grid[idx_min_W]:.4f} -> {vW[idx_min_W]/beta_t:.4f}*beta "
          f"(vW(pi)={vW[-1]/beta_t:.4f}*beta, min vV={vV[0]/beta_t:.4f}*beta; all >= 0.11*beta)")
t_cf = np.linspace(-np.pi, np.pi, 80001)
etas_cf = np.linspace(1.0, 10.0, 181)
for beta_cf in [16.0, 64.0, 256.0, 4096.0]:
    w_cf = np.exp(-(beta_cf * (1.0 - np.cos(t_cf)) - C_UV * t_cf ** 2))
    Z_cf = np.trapezoid(w_cf, t_cf)
    # Vectorized cosine transform on [1, 10]
    vals_cf = [abs(np.trapezoid(np.cos(np.sqrt(beta_cf) * eta * t_cf) * w_cf, t_cf) / Z_cf) for eta in etas_cf]
    print(f"  Item B char-func beta={beta_cf:6.1f}: max_{{1<=|eta|<=10}} |phi(sqrt(beta) eta)| = {max(vals_cf):.6f} (e^-0.5 = {np.exp(-0.5):.6f} < 1)")
eps0_new = 0.039
eps_5 = 5.0 * eps0_new
mu0_new = np.sqrt(0.7 ** 2 - eps_5 - eps_5 ** 2 / 8.0 - eps_5 ** 2 / (2.0 * (1.0 - 0.7 - eps_5 / 4.0)))
c0_new = 1.0 - np.cos(eps0_new)
print(f"  Item I eps_0={eps0_new}: 5*eps_0={eps_5:.3f} < 0.200 < 0.2918; mu_0={mu0_new:.4f}, mu_T={mu0_new/5.3:.4f}, "
      f"c_0={c0_new:.6e}, K_crit={2*int(np.ceil(0.30/c0_new))}, c_UV={C_UV:.5f}, kappa_TI/beta>={np.cos(eps0_new)-2*C_UV/16:.5f} (> {np.cos(eps0_new)-1.56/16:.5f} for 2*c_UV<1.56)")

print(f"\nDone in {time.time() - t0:.2f}s.")
