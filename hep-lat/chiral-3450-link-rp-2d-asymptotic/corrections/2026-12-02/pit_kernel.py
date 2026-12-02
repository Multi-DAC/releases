"""Continuous-momentum port of Wren's exact one-loop kernel (letter 104, verify_track1_d3b_kernel_and_regression.py,
exact_1loop_f_scalar l.133-446), for the free 2D H_T overlap, Dirac (vector) fermion, m = 0.7. Clawd, 2026-12-02.

q(P; k) is the per-momentum summand of Wren's Q_cc, the coefficient of c c* in ln det D_ov[A], where
A_mu(x) = c a_mu e^{ik.x} + c* conj(a_mu) e^{-ik.x}, with a = (-(e^{-ik1} - 1), e^{-ik0} - 1)/sqrt(lambda): her transverse vector
times sqrt(lambda), i.e. unit polarisation. So her Q_cc = sum_P q(P; k)/lambda(k), and in infinite volume

    Pi_T(k) = -int q(p; k) d^2p/(2pi)^2,      R(k) := (1 - pi Pi_T(k))/lambda(k) = (1 + pi int q d^2p/(2pi)^2)/lambda(k).

Her roll-by-k shifts are replaced by evaluating at P + k and P - k directly:
- channel 2 at P is her ch2_at_pk with base P - k;
- t_mk at P is her t_mk_at_pk with base P - k.
"""
import numpy as np

G0 = np.array([[0, 1], [1, 0]], complex)
G1 = np.array([[0, -1j], [1j, 0]], complex)
G5 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)
M_DEFAULT = 0.7


def mm(X, Y):
    return np.einsum("...ij,...jk->...ik", X, Y)


def dag(X):
    return np.swapaxes(X.conj(), -1, -2)


def mat2(cI, c0g, c1g, c5g):
    return (cI[..., None, None] * I2 + c0g[..., None, None] * G0 + c1g[..., None, None] * G1
            + c5g[..., None, None] * G5)


def site_mats(P0, P1, m):
    """R = (2 + Dw)^{-1}, E = |H_T|, Pp, Pm = (1 +- sgn H)/2, Dov_inv for D_ov = I + G5 sgn(H) (Wren's normalisation)."""
    c0, c1 = np.cos(P0), np.cos(P1)
    s0, s1 = np.sin(P0), np.sin(P1)
    z = np.zeros_like(c0)
    b = 2.0 - m - c0 - c1
    denom2 = (2.0 + b) ** 2 + s0 ** 2 + s1 ** 2
    a = b * (2.0 + b) + s0 ** 2 + s1 ** 2
    norm = np.sqrt(a ** 2 + 4.0 * (s0 ** 2 + s1 ** 2))
    E = norm / denom2
    Dw = mat2(b, 1j * s0, 1j * s1, z)
    R = mat2((2.0 + b) / denom2, -1j * s0 / denom2, -1j * s1 / denom2, z)
    H = np.einsum("ij,...jk->...ik", G5, mm(Dw, R))
    Sgn = H / E[..., None, None]
    Pp = 0.5 * (I2 + Sgn)
    Pm = 0.5 * (I2 - Sgn)
    # 1 + a/norm without cancellation near p = 0 (a < 0 there): (norm + a)/norm = 4 s^2/(norm (norm - a))
    s2 = s0 ** 2 + s1 ** 2
    dI = np.where(a < 0, 4.0 * s2 / (norm * (norm - a)), 1.0 + a / np.where(norm > 0, norm, 1.0))
    d_det = 2.0 * dI
    Dov_inv = mat2(dI / d_det, (-2j * s0 / norm) / d_det, (-2j * s1 / norm) / d_det, z)
    V2_0 = mat2(c0, -1j * s0, z, z)
    V2_1 = mat2(c1, z, -1j * s1, z)
    return dict(P0=P0, P1=P1, R=R, E=E, Pp=Pp, Pm=Pm, Dov_inv=Dov_inv, V2_0=V2_0, V2_1=V2_1)


def pol(k0, k1):
    lam = 4.0 * np.sin(k0 / 2.0) ** 2 + 4.0 * np.sin(k1 / 2.0) ** 2
    sl = np.sqrt(lam)
    a0 = -(np.exp(-1j * k1) - 1.0) / sl
    a1 = (np.exp(-1j * k0) - 1.0) / sl
    return a0, a1, lam


def dw1_pk(S, Sk, a0, a1):
    """Block (base + k, base) of Dw1, from her l.300-330, base = S, base + k = Sk."""
    e_p0 = np.exp(1j * S["P0"]); em_pk0 = np.exp(-1j * Sk["P0"])
    e_p1 = np.exp(1j * S["P1"]); em_pk1 = np.exp(-1j * Sk["P1"])
    return (-0.5j * a0 * ((e_p0 - em_pk0)[..., None, None] * I2 - (e_p0 + em_pk0)[..., None, None] * G0)
            - 0.5j * a1 * ((e_p1 - em_pk1)[..., None, None] * I2 - (e_p1 + em_pk1)[..., None, None] * G1))


def g5conj(X):
    """G5 X^dag G5 (her Dw1_mk from Dw1_pk)."""
    return np.einsum("ij,...kj,kl->...il", G5, X.conj(), G5)


def d2_quad_channel(Hp_in, Hm_out, Ep_, Eq_, Pp_, Pm_, Ppq, Pmq):
    s = (Ep_ + Eq_)[..., None, None]
    ep = Ep_[..., None, None]
    A_p = mm(mm(Hm_out, Ppq), Hp_in)
    A_m = mm(mm(Hm_out, Pmq), Hp_in)
    return ((-2.0 / (s ** 2)) * mm(mm(Pp_, A_m), Pp_)
            + (+2.0 / (s ** 2)) * mm(mm(Pm_, A_p), Pm_)
            + (1.0 / (ep * s)) * (mm(mm(Pp_, A_m - A_p), Pm_) + mm(mm(Pm_, A_m - A_p), Pp_)))


def q_density(P0, P1, k0, k1, m=M_DEFAULT, a=None, parts=False):
    """Per-momentum q(P; k) (real), unit polarisation; a = (a0, a1) overrides it (added 12-02 for PI-T-LEMMA checks).
    parts=True returns (tadpole, bubble) separately (added 12-02 02:20 for the F2 repair)."""
    a0, a1, lam = pol(k0, k1)
    if a is not None:
        a0, a1 = a
    S = site_mats(P0, P1, m)
    Sp = site_mats(P0 + k0, P1 + k1, m)
    Sm = site_mats(P0 - k0, P1 - k1, m)
    # blocks with base P: (P+k, P) and (P, P+k)
    Dw1_pk_P = dw1_pk(S, Sp, a0, a1)
    Dw1_mk_P = g5conj(Dw1_pk_P)
    # blocks with base P-k: (P, P-k) and (P-k, P)
    Dw1_pk_Pmk = dw1_pk(Sm, S, a0, a1)
    Dw1_mk_Pmk = g5conj(Dw1_pk_Pmk)
    Dw2_cc = (abs(a0) ** 2) * S["V2_0"] + (abs(a1) ** 2) * S["V2_1"]
    H1_pk_P = 2.0 * np.einsum("ij,...jk->...ik", G5, mm(mm(Sp["R"], Dw1_pk_P), S["R"]))
    H1_mk_P = dag(H1_pk_P)
    H1_pk_Pmk = 2.0 * np.einsum("ij,...jk->...ik", G5, mm(mm(S["R"], Dw1_pk_Pmk), Sm["R"]))
    H1_mk_Pmk = dag(H1_pk_Pmk)
    t_pk = mm(mm(Dw1_mk_P, Sp["R"]), Dw1_pk_P)
    t_mk = mm(mm(Dw1_pk_Pmk, Sm["R"]), Dw1_mk_Pmk)
    H2_cc = 2.0 * np.einsum("ij,...jk->...ik", G5, mm(mm(S["R"], Dw2_cc - t_pk - t_mk), S["R"]))
    inv_Ep = (2.0 / (Sp["E"] + S["E"]))[..., None, None]
    dSgn_pk = inv_Ep * (mm(mm(Sp["Pp"], H1_pk_P), S["Pm"]) + mm(mm(Sp["Pm"], H1_pk_P), S["Pp"]))
    dSgn_mk = dag(dSgn_pk)
    ch1 = d2_quad_channel(H1_pk_P, H1_mk_P, S["E"], Sp["E"], S["Pp"], S["Pm"], Sp["Pp"], Sp["Pm"])
    ch2 = d2_quad_channel(H1_mk_Pmk, H1_pk_Pmk, S["E"], Sm["E"], S["Pp"], S["Pm"], Sm["Pp"], Sm["Pm"])
    d2Sgn = ((1.0 / S["E"][..., None, None]) * (mm(mm(S["Pp"], H2_cc), S["Pm"]) + mm(mm(S["Pm"], H2_cc), S["Pp"]))
             + ch1 + ch2)
    dDov_pk = np.einsum("ij,...jk->...ik", G5, dSgn_pk)
    dDov_mk = np.einsum("ij,...jk->...ik", G5, dSgn_mk)
    d2Dov = np.einsum("ij,...jk->...ik", G5, d2Sgn)
    X = mm(S["Dov_inv"], d2Dov)
    tad = X[..., 0, 0] + X[..., 1, 1]
    Y = mm(mm(S["Dov_inv"], dDov_mk), mm(Sp["Dov_inv"], dDov_pk))
    bub = -(Y[..., 0, 0] + Y[..., 1, 1])
    if parts:
        return tad.real, bub.real
    return (tad + bub).real
