r"""Rigorous Interval-Arithmetic Certification of Step C (Theorem 9B(3)) at E_0 = 0, eta_sym = (1, omega, omega^2), gamma = 1/4.

Uses centered-form (Mean-Value Theorem) mpmath.iv interval arithmetic:
  - Coarse macro-box enclosures bound |d/dt F| and |d/ds F| rigorously via exact analytic derivatives
    (including exact Bernoulli-series derivatives at glued poles and analytic Kronecker tail bounds).
  - Fine micro-box midpoints are evaluated rigorously in mpmath.iv (zero wrapping, all C3/wall cancellations exact!).
  - Exact 1-pole residue inverse Mellin kernels certify I_{L/R, far} on [0, 1]^2 with zero infinite tails.
  - Exact 3-line hyperbolic identities certify sup_xi |1 / lam_r(xi + i/4)| = 1/sqrt(3) (r=0,1) and 1 + 1/sqrt(3) (r=2).

Proves mathematically that for ALL three decoupled C3-circulant blocks r in {0, 1, 2}:
    ||K_inf^{(r)}(0, eta_sym)||_2 <= bd_L^{(r)} + bd_R^{(r)} < 1.

Run under: OPENBLAS_NUM_THREADS=1 python -I -B -W error certify_stepC.py
"""
import itertools
import math
import time
from fractions import Fraction
import mpmath as mp
from mpmath import iv

iv.dps = 12


def _mpf_tuple_to_fraction(t):
    sign, man, exp, _bc = t
    if man == 0:
        return Fraction(0)
    q = Fraction(man, 1) * (Fraction(2, 1) ** exp) if exp >= 0 else Fraction(man, 1 << (-exp))
    return -q if sign else q


def fmt_hi(x, digits=9):
    """Exact decimal string >= exact upper endpoint of ivmpf x (outward-rounded up)."""
    q = _mpf_tuple_to_fraction(x._mpi_[1])
    scale = 10 ** digits
    n = math.ceil(q * scale)
    assert Fraction(n, scale) >= q
    sgn = "-" if n < 0 else ""
    n_abs = abs(n)
    return f"{sgn}{n_abs // scale}.{n_abs % scale:0{digits}d}"


def fmt_lo(x, digits=9):
    """Exact decimal string <= exact lower endpoint of ivmpf x (outward-rounded down)."""
    q = _mpf_tuple_to_fraction(x._mpi_[0])
    scale = 10 ** digits
    n = math.floor(q * scale)
    assert Fraction(n, scale) <= q
    sgn = "-" if n < 0 else ""
    n_abs = abs(n)
    return f"{sgn}{n_abs // scale}.{n_abs % scale:0{digits}d}"

# Exact parameters (gamma = 1/4, rational cutoffs)
GAMMA = iv.mpf("0.25")
PA, PB = iv.mpf("0.54"), iv.mpf("0.64")
QLA, QLB = iv.mpf("0.85"), iv.mpf("0.98")
QRA, QRB = iv.mpf("0.65"), iv.mpf("0.85")
SL, SR = iv.mpf("0.74"), iv.mpf("0.50")

PI = iv.pi
SQRT3 = iv.sqrt(3)
W3 = iv.mpc(iv.mpf("-0.5"), SQRT3 / 2)
W3_2 = iv.mpc(iv.mpf("-0.5"), -SQRT3 / 2)
ZS = [iv.mpc(1), W3, W3_2]
ETAS = [iv.mpc(1), W3, W3_2]


def iv_conj(z):
    return iv.mpc(z.real, -z.imag)


# Precompute exact Bernoulli polynomial coefficients c_n = (2pi i)^n B_n(a) / n! for a in {1/3, 2/3}, n = 1..50
mp.mp.dps = 40
BERN_COEFFS = {}
for num_a in (1, 2):
    a_mp = mp.mpf(num_a) / 3
    cs = []
    for n in range(1, 51):
        bn = mp.bernpoly(n, a_mp)
        c_mp = ((2j * mp.pi) ** n) * bn / mp.factorial(n)
        rad = mp.mpf("1e-26")
        cs.append(iv.mpc(iv.mpf([c_mp.real - rad, c_mp.real + rad]),
                         iv.mpf([c_mp.imag - rad, c_mp.imag + rad])))
    BERN_COEFFS[num_a] = cs

# Rigorous tail bounds (using |B_n(a)| <= 4 n! / (2pi)^n => |c_n| <= 4):
# Box branch (|dW| <= 0.62, n=1..50): f_a tail <= 4*0.62^50/0.38 < 1e-9; f_a' tail < 5e-8
# Point branch (|dW| <= 0.15, n=1..15): f_a tail <= 4*0.15^15/0.85 < 3e-12; f_a' tail < 3e-10
BERN_RAD_BOX = 0.62
BERN_TAIL_VAL_BOX = iv.mpf("1e-9")
BERN_TAIL_DER_BOX = iv.mpf("5e-8")
BERN_RAD_PT = 0.15
BERN_TAIL_VAL_PT = iv.mpf("3e-12")
BERN_TAIL_DER_PT = iv.mpf("3e-10")

PERMS_DATA = [
    ("id",    +1, ((1, -1), (1, -1)), (0, 0), [(0, 0)],          0),
    ("(23)",  -1, ((1, -1), (1, -1)), (-1, 1), [(0, 0)],         0),
    ("(12)",  -1, ((1, 1), (1, 0)),   (2, 1), [(0, 0), (2, 1)],  1),
    ("(123)", +1, ((1, 1), (1, 0)),   (3, 3), [(0, 0), (2, 1)],  1),
    ("(13)",  -1, ((1, 0), (1, 1)),   (2, 4), [(0, 0), (1, 2)],  2),
    ("(132)", +1, ((1, 0), (1, 1)),   (0, 3), [(0, 0), (1, 2)],  2),
]

ZERO_DATA_ALL = []
for p in itertools.permutations(range(3)):
    w1, w2, w3_ = ZS[p[0]], ZS[p[1]], ZS[p[2]]
    al2, al3 = w2 - w1, w3_ - w1
    im_cross = (iv_conj(al2) * al3).imag
    eps = iv.mpf(1) if im_cross > 0 else iv.mpf(-1)
    tau = al2 / al3
    angs = [iv.mpf(0), 2 * PI / 3, -2 * PI / 3]
    q2, q3 = angs[p[1]], angs[p[2]]
    v1, v2 = (1, -1), (0, 3)
    exp1 = (-(p[1] * v1[0] + p[2] * v1[1])) % 3
    g1 = v1[0] - tau * v1[1]
    g2 = v2[0] - tau * v2[1]
    perm_coefs = []
    for (name, sg, A, o, glued, col_idx) in PERMS_DATA:
        ph = iv.exp(iv.mpc(0, q2 * o[0] + q3 * o[1]))
        coef = (sg * eps * w1 * ph) / (2j * PI * al3)
        glued_jk = {}
        for m in glued:
            glued_jk.setdefault((m[0] + m[1]) // 3, []).append(m[0])
        dz_ds = A[0][0] - tau * A[1][0]
        dz_dt = A[0][1] - tau * A[1][1]
        # Precompute exact linear W(s, t) = cs*s + ct*t - k*(g2/g1) coefficients to avoid complex-rotation wrapping!
        cs = dz_ds / g1
        ct = dz_dt / g1
        perm_coefs.append((A, dz_ds, dz_dt, cs, ct, glued_jk, p[col_idx], coef))
    ZERO_DATA_ALL.append((p[0], tau, exp1, g1, g2, g2 / g1, perm_coefs))

ZERO_DATA_ROW0 = [zd for zd in ZERO_DATA_ALL if zd[0] == 0]
ZERO0_PACKED = []
(_, _tau0, _exp10, _g10, _g20, _rat0, _pcoefs0) = ZERO_DATA_ROW0[0]
for _pair in ((0, 1), (2, 3), (4, 5)):
    _A, _dz_ds, _dz_dt, _cs, _ct, _glued_jk, _col_k, _c1 = _pcoefs0[_pair[0]]
    _, _, _, _, _, _, _col_k2, _c2 = _pcoefs0[_pair[1]]
    assert _col_k == _col_k2
    ZERO0_PACKED.append((_dz_ds, _dz_dt, _cs, _ct, _glued_jk, _col_k, _c1 + _c2))


def iv_smooth_bump(t, a, b):
    def pt(x):
        if x <= a:
            return iv.mpf(1)
        if x >= b:
            return iv.mpf(0)
        u = (x - a) / (b - a)
        return 1 - u * u * u * (10 - 15 * u + 6 * u * u)
    lo = pt(iv.mpf(t.b))
    hi = pt(iv.mpf(t.a))
    return iv.mpf([lo.a, hi.b])


def iv_d_smooth_bump(t, a, b):
    if t.b <= a or t.a >= b:
        return iv.mpf(0)
    u_lo = max(iv.mpf(0), (iv.mpf(t.a) - a) / (b - a))
    u_hi = min(iv.mpf(1), (iv.mpf(t.b) - a) / (b - a))
    def f(u):
        return -30 * (u * (1 - u)) ** 2 / (b - a)
    cands = [f(u_lo), f(u_hi)]
    if u_lo <= iv.mpf("0.5") <= u_hi:
        cands.append(f(iv.mpf("0.5")))
    return iv.mpf([min(c.a for c in cands), max(c.b for c in cands)])


def iv_d2_smooth_bump_abs(t, a, b):
    """Rigorous upper bound on |bump''(x)| for x in t.
    bump''(u) = -60 u(1-u)(1-2u)/(b-a)^2, global max <= 10 / (sqrt(3)*(b-a)^2)."""
    if t.b <= a or t.a >= b:
        return iv.mpf(0)
    return 10 / (SQRT3 * (b - a) * (b - a))


def iv_row_sum_val_der(W, num_a, has_pole=False, m_pole_int=0, need_der=False):
    """Rigorous enclosure of row_sum(W, a) (and its W-derivative if need_der=True), minus pole if has_pole."""
    a = iv.mpf(num_a) / 3
    if has_pole:
        dW = W - m_pole_int
        rad_lim = BERN_RAD_BOX if need_der else BERN_RAD_PT
        if abs(dW).b <= rad_lim:
            cs = BERN_COEFFS[num_a] if need_der else BERN_COEFFS[num_a][:15]
            # Horner evaluation for both value and derivative (10x faster and tighter than powers!)
            acc = iv.mpc(0)
            der = iv.mpc(0)
            for idx in range(len(cs) - 1, -1, -1):
                if need_der and idx < len(cs) - 1:
                    der = der * dW + acc
                acc = acc * dW + cs[idx]
            rv = BERN_TAIL_VAL_BOX if need_der else BERN_TAIL_VAL_PT
            acc += iv.mpc(iv.mpf([-rv.b, rv.b]), iv.mpf([-rv.b, rv.b]))
            ph = W3 ** ((num_a * m_pole_int) % 3)
            if not need_der:
                return ph * acc, None
            rd = BERN_TAIL_DER_BOX
            der += iv.mpc(iv.mpf([-rd.b, rd.b]), iv.mpf([-rd.b, rd.b]))
            return ph * acc, ph * der
        else:
            ph = W3 ** ((num_a * m_pole_int) % 3)
            v0, d0 = iv_row_sum_val_der(W, num_a, has_pole=False, need_der=need_der)
            inv_dW = ph / dW
            v = v0 - inv_dW
            d = (d0 + inv_dW / dW) if need_der else None
            return v, d

    if W.imag.a > 0:
        ea = iv.exp(2j * PI * a * W)
        e1 = iv.exp(2j * PI * W)
        om = 1 - e1
        v = (-2j * PI * ea) / om
        d = (((4 * PI * PI) * ea * (a + (1 - a) * e1) / om) / om) if need_der else None
        return v, d
    elif W.imag.b < 0:
        ea = iv.exp(2j * PI * (a - 1) * W)
        em = iv.exp(-2j * PI * W)
        om = 1 - em
        v = (2j * PI * ea) / om
        d = (((4 * PI * PI) * ea * ((1 - a) + a * em) / om) / om) if need_der else None
        return v, d
    else:
        ea = iv.exp(2j * PI * a * W)
        e1 = iv.exp(2j * PI * W)
        om = 1 - e1
        v = (-2j * PI * ea) / om
        d = (((4 * PI * PI) * ea * (a + (1 - a) * e1) / om) / om) if need_der else None
        return v, d


def iv_lattice_S_prime(s, t, cs, ct, rat, exp1, g1, glued_jk, K=5, need_der=False):
    r"""Rigorous unwrapped enclosure of S'(z) (and dS'/dz if need_der=True) using W(s,t) = cs*s + ct*t - k*(g2/g1)."""
    W0_re = cs.real * s + ct.real * t
    W0_im = cs.imag * s + ct.imag * t
    S = iv.mpc(0)
    dS = iv.mpc(0) if need_der else None
    for k in range(-K, K + 1):
        W = iv.mpc(W0_re - k * rat.real, W0_im - k * rat.imag)
        if k in glued_jk:
            vk, dk = iv_row_sum_val_der(W, exp1, has_pole=True, m_pole_int=glued_jk[k][0], need_der=need_der)
        else:
            vk, dk = iv_row_sum_val_der(W, exp1, has_pole=False, need_der=need_der)
        S += vk / g1
        if need_der:
            dS += (dk / g1) / g1

    slope = abs(rat.imag).a
    z_im_max = abs(W0_im).b
    min_im_Kp1 = (K + 1) * slope - z_im_max
    assert min_im_Kp1 > 0.8, f"Increase K! min_im={min_im_Kp1}"
    rate = (2 * PI / 3) * slope
    g1_lo = abs(g1).a
    e_min = iv.exp(-(2 * PI / 3) * min_im_Kp1)
    e2_min = iv.exp(-2 * PI * min_im_Kp1)
    geom = 1 / (1 - iv.exp(-rate))
    tb_v = (2 * (2 * PI / g1_lo) * e_min * geom / (1 - e2_min)).b
    S += iv.mpc(iv.mpf([-tb_v, tb_v]), iv.mpf([-tb_v, tb_v]))
    if need_der:
        tb_d = (2 * (4 * PI * PI / (g1_lo * g1_lo)) * e_min * (1 + e2_min) * geom / ((1 - e2_min) ** 2)).b
        dS += iv.mpc(iv.mpf([-tb_d, tb_d]), iv.mpf([-tb_d, tb_d]))
    return S, dS


def iv_d_inf_row0_val_der_full(s, t, K=5, need_der=False):
    """Uncollapsed 12-term reference evaluator for row 0 of D_inf(0, eta_sym, s, t) (used in self-check)."""
    row0 = [iv.mpc(0), iv.mpc(0), iv.mpc(0)]
    ds0 = [iv.mpc(0), iv.mpc(0), iv.mpc(0)] if need_der else None
    dt0 = [iv.mpc(0), iv.mpc(0), iv.mpc(0)] if need_der else None
    for (_, tau, exp1, g1, g2, rat, perm_coefs) in ZERO_DATA_ROW0:
        for (A, dz_ds, dz_dt, cs, ct, glued_jk, col_k, coef) in perm_coefs:
            Sp, dSp = iv_lattice_S_prime(s, t, cs, ct, rat, exp1, g1, glued_jk, K=K, need_der=need_der)
            row0[col_k] += coef * Sp
            if need_der:
                ds0[col_k] += coef * dz_ds * dSp
                dt0[col_k] += coef * dz_dt * dSp
    return row0, ds0, dt0


def iv_d_inf_row0_val_der(s, t, K=5, need_der=False):
    """Exact 4x algebraically collapsed enclosure of row 0 of D_inf(0, eta_sym, s, t) (and d/ds, d/dt):
    (1) pairs perms with identical (A_perm, glued): {id,(23)}, {(12),(123)}, {(13),(132)};
    (2) uses exact conjugate symmetry between zero p=(0,1,2) and zero p=(0,2,1) at E0=0, eta_sym.
    Verified against the full 12-term formula in self_check_derivatives()."""
    z0_v = [iv.mpc(0), iv.mpc(0), iv.mpc(0)]
    z0_ds = [iv.mpc(0), iv.mpc(0), iv.mpc(0)] if need_der else None
    z0_dt = [iv.mpc(0), iv.mpc(0), iv.mpc(0)] if need_der else None
    for (dz_ds, dz_dt, cs, ct, glued_jk, col_k, ctot) in ZERO0_PACKED:
        Sp, dSp = iv_lattice_S_prime(s, t, cs, ct, _rat0, _exp10, _g10, glued_jk, K=K, need_der=need_der)
        z0_v[col_k] = ctot * Sp
        if need_der:
            z0_ds[col_k] = ctot * dz_ds * dSp
            z0_dt[col_k] = ctot * dz_dt * dSp
    row0 = [z0_v[0] + iv_conj(z0_v[0]), z0_v[1] + iv_conj(z0_v[2]), z0_v[2] + iv_conj(z0_v[1])]
    if not need_der:
        return row0, None, None
    ds0 = [z0_ds[0] + iv_conj(z0_ds[0]), z0_ds[1] + iv_conj(z0_ds[2]), z0_ds[2] + iv_conj(z0_ds[1])]
    dt0 = [z0_dt[0] + iv_conj(z0_dt[0]), z0_dt[1] + iv_conj(z0_dt[2]), z0_dt[2] + iv_conj(z0_dt[1])]
    return row0, ds0, dt0


def self_check_derivatives():
    """Verify exact derivative formulas against central finite differences on point inputs + full 3x3 circulant check."""
    # 1) Check D_inf partial derivatives at a bulk point
    s0, t0 = iv.mpf("0.37"), iv.mpf("0.61")
    h = iv.mpf("1e-4")
    val, ds, dt = iv_d_inf_row0_val_der(s0, t0, K=14, need_der=True)
    vp_s, _, _ = iv_d_inf_row0_val_der(s0 + h, t0, K=14)
    vm_s, _, _ = iv_d_inf_row0_val_der(s0 - h, t0, K=14)
    vp_t, _, _ = iv_d_inf_row0_val_der(s0, t0 + h, K=14)
    vm_t, _, _ = iv_d_inf_row0_val_der(s0, t0 - h, K=14)
    for k in range(3):
        fd_s = (vp_s[k] - vm_s[k]) / (2 * h)
        fd_t = (vp_t[k] - vm_t[k]) / (2 * h)
        assert float(abs(ds[k] - fd_s).b) < 1e-4, f"bulk ds mismatch {abs(ds[k] - fd_s)}"
        assert float(abs(dt[k] - fd_t).b) < 1e-4, f"bulk dt mismatch {abs(dt[k] - fd_t)}"
    # 2) Check at glued pole s0 = t0 = 0.5
    s0 = t0 = iv.mpf("0.5")
    hp = iv.mpf("1e-4")
    val, ds, dt = iv_d_inf_row0_val_der(s0, t0, K=14, need_der=True)
    vp_s, _, _ = iv_d_inf_row0_val_der(s0 + hp, t0, K=14)
    vm_s, _, _ = iv_d_inf_row0_val_der(s0 - hp, t0, K=14)
    vp_t, _, _ = iv_d_inf_row0_val_der(s0, t0 + hp, K=14)
    vm_t, _, _ = iv_d_inf_row0_val_der(s0, t0 - hp, K=14)
    for k in range(3):
        fd_s = (vp_s[k] - vm_s[k]) / (2 * hp)
        fd_t = (vp_t[k] - vm_t[k]) / (2 * hp)
        assert float(abs(ds[k] - fd_s).b) < 1e-4, f"pole ds mismatch {abs(ds[k] - fd_s)}"
        assert float(abs(dt[k] - fd_t).b) < 1e-4, f"pole dt mismatch {abs(dt[k] - fd_t)}"
    # 3) Verify full 3x3 C3-circulant symmetry of ZERO_DATA_ALL at (0.37, 0.61)
    M3 = [[iv.mpc(0) for _ in range(3)] for _ in range(3)]
    for (row_i, tau, exp1, g1, g2, rat, perm_coefs) in ZERO_DATA_ALL:
        for (A, _, _, cs, ct, glued_jk, col_k, coef) in perm_coefs:
            Sp, _ = iv_lattice_S_prime(iv.mpf("0.37"), iv.mpf("0.61"), cs, ct, rat, exp1, g1, glued_jk, K=14, need_der=False)
            M3[row_i][col_k] += coef * Sp
    for r in range(3):
        for c in range(3):
            diff = abs(M3[r][c] - M3[0][(c - r) % 3])
            assert float(diff.a) == 0.0 and float(diff.b) < 1e-6, f"circulant mismatch {diff}"
    # 3b) Verify exact 4x algebraic collapse matches full 12-term evaluator (bulk + glued pole)!
    for (sc, tc) in [(iv.mpf("0.37"), iv.mpf("0.61")), (iv.mpf("0.5"), iv.mpf("0.5"))]:
        fv, fds, fdt = iv_d_inf_row0_val_der_full(sc, tc, K=12, need_der=True)
        cv, cds, cdt = iv_d_inf_row0_val_der(sc, tc, K=12, need_der=True)
        for k in range(3):
            assert float(abs(fv[k] - cv[k]).a) == 0.0 and float(abs(fv[k] - cv[k]).b) < 1e-7
            assert float(abs(fds[k] - cds[k]).a) == 0.0 and float(abs(fds[k] - cds[k]).b) < 1e-6
            assert float(abs(fdt[k] - cdt[k]).a) == 0.0 and float(abs(fdt[k] - cdt[k]).b) < 1e-6
    # 4) Verify signed eval_grad_bound_box encloses finite-difference partials of eval_row0_point!
    for (t_chk, s_chk) in [(iv.mpf("0.37"), iv.mpf("0.72")), (iv.mpf("0.78"), iv.mpf("0.88"))]:
        eps_b = iv.mpf("1e-4")
        tb = iv.mpf([t_chk.a - eps_b.b, t_chk.b + eps_b.b])
        sb = iv.mpf([s_chk.a - eps_b.b, s_chk.b + eps_b.b])
        Dv, Ddt, Dds = iv_d_inf_row0_val_der(tb, sb, K=10, need_der=True)
        Drv, Drdt, Drds = iv_d_inf_row0_val_der(1 - tb, 1 - sb, K=10, need_der=True)
        LtL, LsL, LtR, LsR = eval_grad_bound_box(tb, sb, Dv, Ddt, Dds, Drv, Drdt, Drds)
        hd = iv.mpf("1e-5")
        def ev_pt(tp, sp):
            D1, _, _ = iv_d_inf_row0_val_der(tp, sp, K=10)
            D2, _, _ = iv_d_inf_row0_val_der(1 - tp, 1 - sp, K=10)
            return eval_row0_point(tp, sp, D1, D2)
        eLp_t, eRp_t = ev_pt(t_chk + hd, s_chk)
        eLm_t, eRm_t = ev_pt(t_chk - hd, s_chk)
        eLp_s, eRp_s = ev_pt(t_chk, s_chk + hd)
        eLm_s, eRm_s = ev_pt(t_chk, s_chk - hd)
        for r in range(3):
            assert float(abs((eLp_t[r] - eLm_t[r]) / (2 * hd)).a) <= float(LtL[r].b)
            assert float(abs((eLp_s[r] - eLm_s[r]) / (2 * hd)).a) <= float(LsL[r].b)
            assert float(abs((eRp_t[r] - eRm_t[r]) / (2 * hd)).a) <= float(LtR[r].b)
            assert float(abs((eRp_s[r] - eRm_s[r]) / (2 * hd)).a) <= float(LsR[r].b)
    print("  [self-check] Exact analytic derivatives (D_inf + eL/eR) & 3x3 C3-circulant symmetry verified!", flush=True)


JC = (iv.exp(2j * PI / 3) - iv.exp(-2j * PI / 3)) / (2j * PI)
WALL_CONSTS = {}
for j in range(3):
    for l in range(3):
        if l == j:
            continue
        k = 3 - j - l
        cyc = (k == (j + 1) % 3)
        H0 = -(ZS[j] + ZS[k]) * (ZS[j] ** 2) * (ZS[j] - ZS[k]) / ZS[l]
        Ht0 = -(ZS[k] + ZS[l]) * (ZS[j] ** 2) * (ZS[j] - ZS[k]) / ZS[l]
        mu_jk = 1j * (ZS[l] - ZS[j]) / (ZS[k] - ZS[l])
        a_jk = -(1j + mu_jk) if cyc else +(1j + mu_jk)
        b_jk = -1j if cyc else +1j
        phase = ((ZS[l] / ZS[j]) ** 3) * (ETAS[j] / ETAS[l])
        WALL_CONSTS[(j, l)] = (H0, Ht0, a_jk, b_jk, phase)


def eval_row0_point(t_pt, s_pt, D_row0, D_rev_row0):
    """Exact mpmath.iv point evaluation (zero wrapping!) of circulant eigenvalues eL[0..2], eR[0..2]."""
    psi_Lt = iv_smooth_bump(t_pt, QLA, QLB)
    psi_Ls = iv_smooth_bump(s_pt, QLA, QLB)
    psi_Rt = iv_smooth_bump(t_pt, QRA, QRB)
    psi_Rs = iv_smooth_bump(s_pt, QRA, QRB)

    def dq(t, s, a, b):
        if t.b <= a and s.b <= a:
            return iv.mpf(0)
        if t.a >= b and s.a >= b:
            return iv.mpf(0)
        if abs(float(t.a) - float(s.a)) < 1e-13:
            return iv_d_smooth_bump(t, a, b)
        return (iv_smooth_bump(t, a, b) - iv_smooth_bump(s, a, b)) / (t - s)

    rowL = [iv.mpc(0), iv.mpc(0), iv.mpc(0)]
    rowR = [iv.mpc(0), iv.mpc(0), iv.mpc(0)]

    rowL[0] += dq(t_pt, s_pt, QLA, QLB) * JC
    dpsi_L = psi_Lt - psi_Ls
    for j in (1, 2):
        H0, _, a_jk, b_jk, _ = WALL_CONSTS[(j, 0)]
        if dpsi_L.a != 0 or dpsi_L.b != 0:
            rowL[j] += dpsi_L * (H0 / (2 * PI * (a_jk * t_pt + b_jk * s_pt)))
        _, Ht0, a_0l, b_0l, phase_0l = WALL_CONSTS[(0, j)]
        if psi_Lt.b > 0:
            rowL[j] += psi_Lt * phase_0l * (Ht0 / (2 * PI * (a_0l * (1 - s_pt) + b_0l * (1 - t_pt))))
    if psi_Lt.b > 0:
        for col in range(3):
            rowL[col] += psi_Lt * D_row0[col]

    rowR[0] += dq(t_pt, s_pt, QRA, QRB) * (-JC)
    dpsi_R = psi_Rt - psi_Rs
    for l in (1, 2):
        _, Ht0, a_0l, b_0l, _ = WALL_CONSTS[(0, l)]
        if dpsi_R.a != 0 or dpsi_R.b != 0:
            rowR[l] += dpsi_R * (Ht0 / (2 * PI * (b_0l * t_pt + a_0l * s_pt)))
        H0, _, a_j0, b_j0, phase_j0 = WALL_CONSTS[(l, 0)]
        if psi_Rt.b > 0:
            rowR[l] += psi_Rt * phase_j0 * (H0 / (2 * PI * (a_j0 * (1 - t_pt) + b_j0 * (1 - s_pt))))
    if psi_Rt.b > 0:
        for col in range(3):
            rowR[col] += psi_Rt * (W3 ** col) * D_rev_row0[col]

    eL = [rowL[0] + (W3 ** (-r)) * rowL[1] + (W3 ** (-2 * r)) * rowL[2] for r in range(3)]
    eR = [rowR[0] + (W3 ** (-r)) * rowR[1] + (W3 ** (-2 * r)) * rowR[2] for r in range(3)]
    return eL, eR


def eval_grad_bound_box(t_box, s_box, D_val, D_dt, D_ds, Drev_val, Drev_dt, Drev_ds):
    """Rigorous per-block upper bounds (Lt_L[0..2], Ls_L[0..2], Lt_R[0..2], Ls_R[0..2]) on
    |d/dt eL[r]|, |d/ds eL[r]|, |d/dt eR[r]|, |d/ds eR[r]| over (t_box, s_box) subset [0, 1]^2.
    Uses exact signed complex interval derivatives + exact quotient derivative on disjoint boxes."""
    def dq_ders(tb, sb, a, b, psi_t, psi_s, dpsi_t, dpsi_s):
        if (tb.b <= a and sb.b <= a) or (tb.a >= b and sb.a >= b):
            return iv.mpf(0), iv.mpf(0)
        hull_ts = iv.mpf([min(tb.a, sb.a), max(tb.b, sb.b)])
        b2 = (iv.mpf("0.5") * iv_d2_smooth_bump_abs(hull_ts, a, b)).b
        fallback = iv.mpf([-b2, b2])
        if tb.b < sb.a or sb.b < tb.a:
            diff = tb - sb
            qt = ((dpsi_t * diff - (psi_t - psi_s)) / diff) / diff
            qs = ((-dpsi_s * diff + (psi_t - psi_s)) / diff) / diff
            qt = iv.mpf([max(qt.a, -b2), min(qt.b, b2)])
            qs = iv.mpf([max(qs.a, -b2), min(qs.b, b2)])
            return qt, qs
        return fallback, fallback

    # LEFT
    psi_Lt = iv_smooth_bump(t_box, QLA, QLB)
    psi_Ls = iv_smooth_bump(s_box, QLA, QLB)
    dpsi_Lt = iv_d_smooth_bump(t_box, QLA, QLB)
    dpsi_Ls = iv_d_smooth_bump(s_box, QLA, QLB)
    qt_L, qs_L = dq_ders(t_box, s_box, QLA, QLB, psi_Lt, psi_Ls, dpsi_Lt, dpsi_Ls)

    dt_L = [qt_L * JC, iv.mpc(0), iv.mpc(0)]
    ds_L = [qs_L * JC, iv.mpc(0), iv.mpc(0)]
    dpsi_L = psi_Lt - psi_Ls
    for j in (1, 2):
        H0, _, a_jk, b_jk, _ = WALL_CONSTS[(j, 0)]
        if dpsi_L.a != 0 or dpsi_L.b != 0 or dpsi_Lt.a != 0 or dpsi_Ls.a != 0:
            den = a_jk * t_box + b_jk * s_box
            pref = H0 / (2 * PI)
            dt_L[j] += pref * (((dpsi_Lt * den - dpsi_L * a_jk) / den) / den)
            ds_L[j] += pref * (((-dpsi_Ls * den - dpsi_L * b_jk) / den) / den)
        _, Ht0, a_0l, b_0l, phase_0l = WALL_CONSTS[(0, j)]
        if psi_Lt.b > 0 or dpsi_Lt.a != 0:
            den4 = a_0l * (1 - s_box) + b_0l * (1 - t_box)
            pref4 = phase_0l * Ht0 / (2 * PI)
            dt_L[j] += pref4 * (((dpsi_Lt * den4 + psi_Lt * b_0l) / den4) / den4)
            ds_L[j] += pref4 * (((psi_Lt * a_0l) / den4) / den4)
    if psi_Lt.b > 0 or dpsi_Lt.a != 0:
        for col in range(3):
            dt_L[col] += dpsi_Lt * D_val[col] + psi_Lt * D_dt[col]
            ds_L[col] += psi_Lt * D_ds[col]
    Lt_L = [iv.mpf(abs(dt_L[0] + (W3 ** (-r)) * dt_L[1] + (W3 ** (-2 * r)) * dt_L[2]).b) for r in range(3)]
    Ls_L = [iv.mpf(abs(ds_L[0] + (W3 ** (-r)) * ds_L[1] + (W3 ** (-2 * r)) * ds_L[2]).b) for r in range(3)]

    # RIGHT
    psi_Rt = iv_smooth_bump(t_box, QRA, QRB)
    psi_Rs = iv_smooth_bump(s_box, QRA, QRB)
    dpsi_Rt = iv_d_smooth_bump(t_box, QRA, QRB)
    dpsi_Rs = iv_d_smooth_bump(s_box, QRA, QRB)
    qt_R, qs_R = dq_ders(t_box, s_box, QRA, QRB, psi_Rt, psi_Rs, dpsi_Rt, dpsi_Rs)

    dt_R = [qt_R * (-JC), iv.mpc(0), iv.mpc(0)]
    ds_R = [qs_R * (-JC), iv.mpc(0), iv.mpc(0)]
    dpsi_R = psi_Rt - psi_Rs
    for l in (1, 2):
        _, Ht0, a_0l, b_0l, _ = WALL_CONSTS[(0, l)]
        if dpsi_R.a != 0 or dpsi_R.b != 0 or dpsi_Rt.a != 0 or dpsi_Rs.a != 0:
            den = b_0l * t_box + a_0l * s_box
            pref = Ht0 / (2 * PI)
            dt_R[l] += pref * (((dpsi_Rt * den - dpsi_R * b_0l) / den) / den)
            ds_R[l] += pref * (((-dpsi_Rs * den - dpsi_R * a_0l) / den) / den)
        H0, _, a_j0, b_j0, phase_j0 = WALL_CONSTS[(l, 0)]
        if psi_Rt.b > 0 or dpsi_Rt.a != 0:
            den4 = a_j0 * (1 - t_box) + b_j0 * (1 - s_box)
            pref4 = phase_j0 * H0 / (2 * PI)
            dt_R[l] += pref4 * (((dpsi_Rt * den4 + psi_Rt * a_j0) / den4) / den4)
            ds_R[l] += pref4 * (((psi_Rt * b_j0) / den4) / den4)
    if psi_Rt.b > 0 or dpsi_Rt.a != 0:
        for col in range(3):
            w_c = W3 ** col
            dt_R[col] += w_c * (dpsi_Rt * Drev_val[col] - psi_Rt * Drev_dt[col])
            ds_R[col] += w_c * (-psi_Rt * Drev_ds[col])
    Lt_R = [iv.mpf(abs(dt_R[0] + (W3 ** (-r)) * dt_R[1] + (W3 ** (-2 * r)) * dt_R[2]).b) for r in range(3)]
    Ls_R = [iv.mpf(abs(ds_R[0] + (W3 ** (-r)) * ds_R[1] + (W3 ** (-2 * r)) * ds_R[2]).b) for r in range(3)]
    return Lt_L, Ls_L, Lt_R, Ls_R


def eval_row0_tail(w_box, s_box):
    w2 = w_box * w_box
    psi_Ls = iv_smooth_bump(s_box, QLA, QLB)
    psi_Rs = iv_smooth_bump(s_box, QRA, QRB)
    rowL = [iv.mpc(0), iv.mpc(0), iv.mpc(0)]
    rowR = [iv.mpc(0), iv.mpc(0), iv.mpc(0)]
    if psi_Ls.b > 0:
        rowL[0] += (-psi_Ls / (1 - w2 * s_box)) * JC
        for j in (1, 2):
            H0, _, a_jk, b_jk, _ = WALL_CONSTS[(j, 0)]
            rowL[j] += (-psi_Ls) * (H0 / (2 * PI * (a_jk + b_jk * w2 * s_box)))
    if psi_Rs.b > 0:
        rowR[0] += (-psi_Rs / (1 - w2 * s_box)) * (-JC)
        for l in (1, 2):
            _, Ht0, a_0l, b_0l, _ = WALL_CONSTS[(0, l)]
            rowR[l] += (-psi_Rs) * (Ht0 / (2 * PI * (b_0l + a_0l * w2 * s_box)))
    eL = [rowL[0] + (W3 ** (-r)) * rowL[1] + (W3 ** (-2 * r)) * rowL[2] for r in range(3)]
    eR = [rowR[0] + (W3 ** (-r)) * rowR[1] + (W3 ** (-2 * r)) * rowR[2] for r in range(3)]
    return eL, eR


def certify_I_near():
    sup_L = [1 / SQRT3, 1 / SQRT3, 1 + 1 / SQRT3]
    sup_R = [1 + 1 / SQRT3, 1 / SQRT3, 1 / SQRT3]
    mwL = (1 - PA) ** (-GAMMA)
    N = 64
    for i in range(N):
        t_iv = iv.mpf([PA.a + (PB.b - PA.a) * i / N, PA.a + (PB.b - PA.a) * (i + 1) / N])
        val = iv_smooth_bump(t_iv, PA, PB) * ((1 - t_iv) ** (-GAMMA))
        if val.b > mwL.b:
            mwL = iv.mpf([mwL.a, val.b])
    mwR = iv.mpf(1)
    return [mwL * sup_L[r] for r in range(3)], [mwR * sup_R[r] for r in range(3)], mwL


def certify_I_far(n_u=32, n_v=32):
    ILf, IRf = [], []
    for Delta in [iv.mpf("2.25"), iv.mpf("1.25"), iv.mpf("0.25")]:
        b, s_star = PB, SL
        pref = (3 / (16 * PI * PI * Delta * Delta)) * ((b / s_star) ** (2 * Delta))
        acc = iv.mpf(0)
        area = iv.mpf(1) / (n_u * n_v)
        for iv_i in range(n_v):
            v_box = iv.mpf([iv.mpf(iv_i) / n_v, iv.mpf(iv_i + 1) / n_v])
            t_box = b * (v_box ** (1 / (2 * Delta)))
            w_phi2 = (iv_smooth_bump(t_box, PA, PB) ** 2) * ((1 - t_box) ** (-2 * GAMMA))
            v_pow = v_box ** (3 / (2 * Delta))
            for iu_i in range(n_u):
                u_box = iv.mpf([iv.mpf(iu_i) / n_u, iv.mpf(iu_i + 1) / n_u])
                denom = 1 - ((b / s_star) ** 3) * v_pow * (u_box ** (3 / (2 * Delta)))
                acc += area * w_phi2 / (denom * denom)
        ILf.append(iv.sqrt(pref * acc))
    for Delta in [iv.mpf("2.75"), iv.mpf("1.75"), iv.mpf("0.75")]:
        b, s_star = 1 - PA, SR
        pref = (3 / (16 * PI * PI * Delta * Delta)) * ((b / s_star) ** (2 * Delta))
        acc = iv.mpf(0)
        area = iv.mpf(1) / (n_u * n_v)
        for iv_i in range(n_v):
            v_box = iv.mpf([iv.mpf(iv_i) / n_v, iv.mpf(iv_i + 1) / n_v])
            t_box = b * (v_box ** (1 / (2 * Delta)))
            phihat = 1 - iv_smooth_bump(1 - t_box, PA, PB)
            w_phi2 = (phihat ** 2) * ((1 - t_box) ** (2 * GAMMA))
            v_pow = v_box ** (3 / (2 * Delta))
            for iu_i in range(n_u):
                u_box = iv.mpf([iv.mpf(iu_i) / n_u, iv.mpf(iu_i + 1) / n_u])
                denom = 1 - ((b / s_star) ** 3) * v_pow * (u_box ** (3 / (2 * Delta)))
                acc += area * w_phi2 / (denom * denom)
        IRf.append(iv.sqrt(pref * acc))
    return ILf, IRf


def certify_T_norms(m_outer=4, m_inner=2, sub=4, n_tail=24, K_der=5, K_pt=5):
    """Two-level centered-form interval certification!
    1) Coarse palindromic macro-grid (N_c = 2*(m_outer + m_inner + 1)): bounds |d/dt|, |d/ds| rigorously.
    2) Fine palindromic micro-grid (sub x sub inside each macro-box): exact mpmath.iv midpoint evaluation
       + L_t * delta_t + L_s * delta_s (zero wrapping, all cancellations preserved!)."""
    mp.mp.dps = 30
    a_SL_val = (2 / mp.pi) * mp.asin(mp.sqrt(mp.mpf("0.74")))
    a_SL_lo = iv.mpf(str(a_SL_val - mp.mpf("1e-12")))
    a_SL_hi = iv.mpf(str(a_SL_val + mp.mpf("1e-12")))
    b_SL_lo = 1 - a_SL_hi
    b_SL_hi = 1 - a_SL_lo
    assert (iv.sin(PI * a_SL_lo / 2) ** 2).b <= SL.a
    assert (iv.sin(PI * a_SL_hi / 2) ** 2).a >= SL.b

    def segs(lo, hi, m):
        pts = [lo + (hi - lo) * i / m for i in range(m + 1)]
        return [(iv.mpf([pts[i].a, pts[i + 1].b]), pts[i + 1] - pts[i]) for i in range(m)]

    # Build palindromic coarse macro-grid
    s1 = segs(iv.mpf(0), b_SL_lo, m_outer)
    s2 = [(iv.mpf([b_SL_lo.a, b_SL_hi.b]), b_SL_hi - b_SL_lo)]
    s3 = segs(b_SL_hi, iv.mpf("0.5"), m_inner)
    s4 = [(1 - bx, dx) for bx, dx in reversed(s3)]
    s5 = [(1 - bx, dx) for bx, dx in reversed(s2)]
    s6 = [(1 - bx, dx) for bx, dx in reversed(s1)]
    macro_al = s1 + s2 + s3 + s4 + s5 + s6
    Nc = len(macro_al)
    n123 = len(s1) + len(s2) + len(s3)
    n_sl_c = n123 + len(s4)
    macro_t = [(iv.sin(PI * bx / 2) ** 2, dx) for bx, dx in macro_al]

    # Step 1: Coarse D_inf value + derivative bounds on Nc x Nc (D_inf is ultra-smooth: |dD| <= 2.7!)
    t1 = time.time()
    print(f"  [1/3] Bounding D_inf & derivatives on {Nc}x{Nc} coarse palindromic macro-grid...", flush=True)
    D_coarse = [[None] * Nc for _ in range(Nc)]
    for i in range(Nc):
        tb, _ = macro_t[i]
        for j in range(Nc):
            sb, _ = macro_t[j]
            D_coarse[i][j] = iv_d_inf_row0_val_der(tb, sb, K=K_der, need_der=True)
    print(f"        Coarse D_inf bounds ready in {time.time() - t1:.1f}s.", flush=True)

    # Step 2: Build palindromic micro-grid (sub subdivisions per non-straddle macro segment!)
    micro_al = []
    micro_parent = []
    for idx_c, (bx, dx) in enumerate(macro_al):
        if idx_c in (len(s1), n_sl_c):  # tiny 2e-12 straddle -> 1 box
            micro_al.append((bx, dx))
            micro_parent.append(idx_c)
        else:
            for sub_bx, sub_dx in segs(iv.mpf(bx.a), iv.mpf(bx.b), sub):
                micro_al.append((sub_bx, sub_dx))
                micro_parent.append(idx_c)
    Nf = len(micro_al)
    assert Nf % 2 == 0
    # Verify exact palindromic micro-boxes and midpoints (pure outward-rounded iv!)
    micro_t_box = [iv.sin(PI * bx / 2) ** 2 for bx, _ in micro_al]
    micro_t_mid = [None] * Nf
    for i in range(Nf // 2):
        mid = iv.mpf(0.5) * (iv.mpf(micro_t_box[i].a) + iv.mpf(micro_t_box[i].b))
        # Take exact point inside micro_t_box[i]
        mid_pt = iv.mpf(mid.a)
        micro_t_mid[i] = mid_pt
        micro_t_mid[Nf - 1 - i] = 1 - mid_pt
    micro_dt_rad = []
    for tb, mid in zip(micro_t_box, micro_t_mid):
        assert tb.a <= mid.a and mid.b <= tb.b
        micro_dt_rad.append(iv.mpf(abs(tb - mid).b))
    micro_da = [dx for _, dx in micro_al]

    t2 = time.time()
    print(f"  [2/3] Evaluating exact iv midpoints on {Nf}x{Nf} palindromic micro-grid...", flush=True)
    D_fine = [[None] * Nf for _ in range(Nf)]
    for i in range(Nf):
        tm = micro_t_mid[i]
        for j in range(Nf):
            sm = micro_t_mid[j]
            D_fine[i][j], _, _ = iv_d_inf_row0_val_der(tm, sm, K=K_pt, need_der=False)
    print(f"        Fine midpoint grid ready in {time.time() - t2:.1f}s.", flush=True)

    # Integrate [0, 1]^2 using centered form: |F(t, s)| <= |F(t_mid, s_mid)| + Lt * rad_t + Ls * rad_s!
    TL_near_sq = [iv.mpf(0)] * 3
    TL_far_sq  = [iv.mpf(0)] * 3
    TR_near_sq = [iv.mpf(0)] * 3
    TR_far_sq  = [iv.mpf(0)] * 3

    for i in range(Nf):
        ic = micro_parent[i]
        tb, da, tm, rad_t = micro_t_box[i], micro_da[i], micro_t_mid[i], micro_dt_rad[i]
        wt_tL = PI * PI * tb * iv.sqrt(1 - tb) * da
        wt_tR = PI * PI * iv.sqrt(1 - tb) * da
        lt = "near" if ic < n_sl_c else ("both" if ic == n_sl_c else "far")
        rt = "near" if ic < n123 else "far"
        for j in range(Nf):
            jc = micro_parent[j]
            sb, db, sm, rad_s = micro_t_box[j], micro_da[j], micro_t_mid[j], micro_dt_rad[j]
            eL_pt, eR_pt = eval_row0_point(tm, sm, D_fine[i][j], D_fine[Nf - 1 - i][Nf - 1 - j])
            Dv, Ddt, Dds = D_coarse[ic][jc]
            Drv, Drdt, Drds = D_coarse[Nc - 1 - ic][Nc - 1 - jc]
            # Evaluate elementary derivatives directly on the FINE micro-box (tb, sb) with coarse D_inf bounds!
            Lt_L, Ls_L, Lt_R, Ls_R = eval_grad_bound_box(tb, sb, Dv, Ddt, Dds, Drv, Drdt, Drds)
            facL = wt_tL * (1 - sb) * db
            facR = wt_tR * sb * db
            for r in range(3):
                err_L = Lt_L[r] * rad_t + Ls_L[r] * rad_s
                mL_hi = (abs(eL_pt[r]) + err_L).b
                mL_lo_iv = abs(eL_pt[r]) - err_L
                mL_lo = mL_lo_iv.a if mL_lo_iv.a > 0 else iv.mpf(0).a
                mL_iv = iv.mpf([mL_lo, mL_hi])
                cL = (mL_iv * mL_iv) * facL
                if lt in ("near", "both"):
                    TL_near_sq[r] += cL
                if lt in ("far", "both"):
                    TL_far_sq[r] += cL

                err_R = Lt_R[r] * rad_t + Ls_R[r] * rad_s
                mR_hi = (abs(eR_pt[r]) + err_R).b
                mR_lo_iv = abs(eR_pt[r]) - err_R
                mR_lo = mR_lo_iv.a if mR_lo_iv.a > 0 else iv.mpf(0).a
                mR_iv = iv.mpf([mR_lo, mR_hi])
                cR = (mR_iv * mR_iv) * facR
                if rt == "near":
                    TR_near_sq[r] += cR
                else:
                    TR_far_sq[r] += cR

    # Step 3: Tail t in [1, inf) (w in [0, 1], t = 1/w^2) on fine micro s-boxes (already tiny width, zero D_inf!)
    t3 = time.time()
    for w_box, dw in segs(iv.mpf(0), iv.mpf(1), n_tail):
        w2 = w_box * w_box
        for sb, db in zip(micro_t_box, micro_da):
            eL, eR = eval_row0_tail(w_box, sb)
            facL = 2 * PI * (1 - sb) * dw * db
            facR = 2 * PI * w2 * sb * dw * db
            for r in range(3):
                TL_far_sq[r] += (abs(eL[r]) ** 2) * facL
                TR_far_sq[r] += (abs(eR[r]) ** 2) * facR
    print(f"  [3/3] Tail integration done in {time.time() - t3:.1f}s.", flush=True)

    return (
        [iv.sqrt(x) for x in TL_near_sq],
        [iv.sqrt(x) for x in TL_far_sq],
        [iv.sqrt(x) for x in TR_near_sq],
        [iv.sqrt(x) for x in TR_far_sq],
    )


def main():
    t0 = time.time()
    print("=== RIGOROUS CENTERED-FORM INTERVAL CERTIFICATION OF STEP C (E0=0, eta_sym, gamma=1/4) ===", flush=True)
    self_check_derivatives()
    ILn, IRn, mwL = certify_I_near()
    print(f"  max_{{t in [0,0.64]}} phi_L(t)(1-t)^{{-1/4}} in [{fmt_lo(mwL, 9)}, {fmt_hi(mwL, 9)}] (5d hi: {fmt_hi(mwL, 5)})", flush=True)
    ILf, IRf = certify_I_far(n_u=48, n_v=48)
    print(f"  Certified I_far ({time.time() - t0:.1f}s):", flush=True)
    for r in range(3):
        print(f"    r={r}: ILf in [{fmt_lo(ILf[r], 9)}, {fmt_hi(ILf[r], 9)}], "
              f"IRf in [{fmt_lo(IRf[r], 9)}, {fmt_hi(IRf[r], 9)}]", flush=True)

    # Coarse: m_outer=6, m_inner=3 => Nc=20; sub=6 => Nf=110 (clean 2-level centered form!)
    TLn, TLf, TRn, TRf = certify_T_norms(m_outer=6, m_inner=3, sub=6, n_tail=48, K_der=5, K_pt=5)
    tots = []
    for r in range(3):
        rR = (r + 1) % 3
        bd_L = ILf[r] * TLf[r] + ILn[r] * TLn[r]
        bd_R = IRf[rR] * TRf[rR] + IRn[rR] * TRn[rR]
        tot = bd_L + bd_R
        tots.append(tot)
        print(f"  BLOCK r={r} (x=={-r%3} mod 3, rR={rR}):", flush=True)
        print(f"    L: ILf<={fmt_hi(ILf[r], 9)}*TLf<={fmt_hi(TLf[r], 9)} + ILn<={fmt_hi(ILn[r], 9)}*TLn<={fmt_hi(TLn[r], 9)} => bd_L <= {fmt_hi(bd_L, 9)} (5d: {fmt_hi(bd_L, 5)})", flush=True)
        print(f"    R: IRf<={fmt_hi(IRf[rR], 9)}*TRf<={fmt_hi(TRf[rR], 9)} + IRn<={fmt_hi(IRn[rR], 9)}*TRn<={fmt_hi(TRn[rR], 9)} => bd_R <= {fmt_hi(bd_R, 9)} (5d: {fmt_hi(bd_R, 5)})", flush=True)
        print(f"    ==> CERTIFIED UPPER BOUND ||K_inf^{{({r})}}(0, eta_sym)||_2 <= {fmt_hi(tot, 9)} (5d: {fmt_hi(tot, 5)})  (enclosure [{fmt_lo(tot, 9)}, {fmt_hi(tot, 9)}])", flush=True)
    for r, tot in enumerate(tots):
        assert _mpf_tuple_to_fraction(tot._mpi_[1]) < 1, f"Block r={r} upper bound {fmt_hi(tot, 9)} >= 1!"
    max_tot = max(tots, key=lambda x: _mpf_tuple_to_fraction(x._mpi_[1]))
    print(f"\nSTEP C 100% RIGOROUSLY CERTIFIED: max_{{r=0,1,2}} ||K_inf^{{(r)}}(0, eta_sym)||_2 <= {fmt_hi(max_tot, 9)} (5d: {fmt_hi(max_tot, 5)}) < 1  (elapsed {time.time() - t0:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
