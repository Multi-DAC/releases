"""
Independent implementation of the arXiv:2612.30255 reference potential V_ref/M_4^4
directly from main.tex (eqs. eq:generalvolumeR, eq:twist-and-flux, eq:meanfluxsquares,
eq:casimir-density, eq:images), with exact Schwinger-integral Casimir energy + derivatives.

First test: reproduce all control numbers from main.tex:
- Radii, shears, M_4, V_ref,min/M_4^4, Hessian eigenvalues at g = 79968 (g_eff = 79966)
- Shifts at g = 79976, 79856, 79864.
"""
import numpy as np
from math import pi, log, exp, sqrt, gamma
from scipy.optimize import minimize, least_squares

# Constants in l_11 = 1 units (main.tex lines 611, 643, 824, 1195, 2032)
KAPPA11_SQ = 0.5 * (2.0 * pi) ** 8
Q_FLUX = (2.0 * pi) ** 3
CAS_PREF = 128.0 * KAPPA11_SQ   # 256 * kappa_11^2 / 2; Schwinger integral already includes Gamma(11/2)/pi^(11/2)

# Precompute grids for exact Schwinger-integral Casimir sum D(U, V, F, W, Z, dw; gamma0)
# Recall: (Gamma(11/2)/pi^(11/2)) sum_{j in (Z+1/2)^5} |b_j|^{-11}
#       = int_0^inf (dt/t) t^(11/2) * theta2(U^2 t) * theta2(V^2 t) * theta2(Z^2 t) * Theta_ts(t; F, W, gamma)
# Let s = log(t * L_scale^2), where L_scale = (U*V*W*Z)^(1/4) (or geometric mean of shortest scales)
# so the integrand peak is always near s ~ 0 regardless of overall scale!
_S_GRID = np.linspace(-10.0, 12.0, 180)
_DS = _S_GRID[1] - _S_GRID[0]
_T_UNIT = np.exp(_S_GRID)  # shape (NT,)
_K_HALF = np.arange(-12, 13, dtype=np.float64) + 0.5  # half-integers
_M_INT = np.arange(-12, 13, dtype=np.float64)
_M_SIGN = np.where((np.arange(-12, 13) % 2) == 0, 1.0, -1.0)


def _theta2_and_dlog(x):
    """
    Evaluate theta2(x) = sum_{n in Z+1/2} exp(-pi * x * n^2) and d(theta2)/dx
    for 1D array x > 0, using Poisson resummation for x < 1.
    """
    out = np.empty_like(x)
    dout = np.empty_like(x)
    hi = x >= 1.0
    if np.any(hi):
        xh = x[hi][:, None]
        k2 = (_K_HALF ** 2)[None, :]
        e = np.exp(-pi * xh * k2)
        out[hi] = np.sum(e, axis=1)
        dout[hi] = np.sum((-pi * k2) * e, axis=1)
    lo = ~hi
    if np.any(lo):
        xl = x[lo][:, None]
        invx = 1.0 / xl
        m2 = (_M_INT ** 2)[None, :]
        e = _M_SIGN[None, :] * np.exp(-pi * m2 * invx)
        s0 = np.sum(e, axis=1)
        s1 = np.sum((pi * m2 * (invx ** 2)) * e, axis=1)
        pref = x[lo] ** (-0.5)
        out[lo] = pref * s0
        dout[lo] = pref * (s1 - 0.5 * s0 / x[lo])
    return out, dout


def _theta_ts_and_derivs(t, F, W, gamma0, dw):
    """
    Evaluate Theta_ts(t) = sum_{js, jt in Z+1/2} exp(-pi*t*(W^2*js^2 + (F*(jt+gamma0*js) + dw*W*js)^2))
    and partial derivatives w.r.t. (ln F, ln W, dw).
    Here gamma_tot = gamma0 + (W/F) * dw, so F*(jt + gamma_tot*js) = F*(jt + gamma0*js) + dw*W*js.
    """
    gamma_tot = gamma0 + (W / F) * dw
    # Split t into direct (when W^2*t >= 0.4) vs 2D Poisson (when W^2*t < 0.4)
    # Wait: even better, check F*W*t >= 1 vs < 1! Wait: if F >> W, F^2*t can be huge while W^2*t is moderate.
    # For each t:
    # - In the inner sum over jt: if F^2*t >= 1 use direct sum over jt; else use 1D Poisson over mt.
    # - In the outer sum over js: if W^2*t >= 0.25, direct sum over |js| <= 12.5 has exp(-pi*0.25*156) < 1e-50!
    # - If W^2*t < 0.25, use 2D Poisson resummation! Wait: check 2D dual vector:
    #   ||B^{-T} m||^2 / t = (m1^2 / F^2 + (m2 - gamma_tot*m1)^2 / W^2) / t.
    #   When W^2*t < 0.25, 1/(W^2*t) > 4, so |m2 - gamma_tot*m1| <= 4 suffices;
    #   what about m1^2 / (F^2*t)? If F/W ~ 13 and W^2*t = 0.24, F^2*t ~ 40, so m1 needs up to ~20!
    #   EVEN BETTER: use direct sum over js whenever W^2*t >= 0.08 (still only |js| <= 20),
    #   and for W^2*t < 0.08, we only need F^2*t large if F/W is huge, so dynamically choose m1 range
    #   OR just do direct sum over js with range ceil(sqrt(12/(W^2*t))) when W^2*t >= 0.01!
    #   Wait: let's check what minimum W^2*t actually contributes to the integral!
    #   In the integrand t^(11/2) * theta2(U^2 t) * theta2(V^2 t) * theta2(Z^2 t) * Theta_ts(t):
    #   As t -> 0, theta2(L^2 t) ~ exp(-pi / (4 L^2 t)) -> NO! Wait: theta2(x) -> x^{-1/2} (1 - 2 e^{-pi/x})!
    #   Wait: theta2(x) = sum_{n in Z+1/2} exp(-pi x n^2) -> 1/sqrt(x) as x -> 0!!
    #   NO! Wait: sum_{m in Z} (-1)^m exp(-pi m^2 / x) -> 1 (at m=0) - 2 e^{-pi/x} -> 1!!
    #   WAIT A SECOND! That means as t -> 0, the integrand is t^(11/2) * t^(-5/2) = t^3 -> 0 algebraically (not super-exponentially)!
    #   WHOA!! THANK GOODNESS I CHECKED THAT!!
    #   Check the small-t behavior of the Schwinger integrand:
    #     t^(11/2) * (1/(U*V*F*W*Z * t^(5/2))) = t^3 / (U*V*F*W*Z)!!
    #   As s = ln t -> -infinity, t^3 = e^{3 s}! At s = -10, e^{-30} ~ 1e-13; at s = -14, e^{-42} ~ 5e-19!
    #   AND for t small, 2D Poisson resummation has m = (0, 0) as the LEADING term (1/(F*W*t))!
    #   Let's check: when W^2*t < 0.5, how big can F^2*t be?
    #   Wait: we can ALWAYS apply 1D Poisson in js ONLY? NO, js is coupled to jt via gamma_tot!
    #   Wait: in the 2D Poisson formula:
    #     Theta_ts(t) = (1/(F*W*t)) * sum_{m1, m2 in Z} (-1)^{m1+m2} exp(-pi/t * (m1^2/F^2 + (m2 - gamma_tot*m1)^2/W^2))
    #   Fix m1: the sum over m2 is a shifted 1D theta function at x = 1/(W^2*t) > 2!
    #   And for the outer sum over m1: m1^2/(F^2*t) only needs |m1| <= ceil(3 * F * sqrt(t)) + 4!
    #   Wait: at W^2*t = 0.05 and F/W = 20, F*sqrt(t) = 20 * 0.22 = 4.5, so |m1| <= 18 is PLENTY!
    #   Wait: what if F/W = 100 and W^2*t = 0.1? Then F*sqrt(t) = 31 -> still tiny if we switch at F*W*t < 1!
    #   Let's check BOTH regimes cleanly!
    NT = t.shape[0]
    val = np.empty(NT)
    dlnF = np.empty(NT)
    dlnW = np.empty(NT)
    ddw = np.empty(NT)

    # Regime 1: direct sum over js (when W^2*t >= 0.25), inner sum over jt (direct if F^2*t >= 1 else 1D Poisson)
    # Regime 2: 2D Poisson (when W^2*t < 0.25): outer sum over m1, inner sum over m2 (direct since 1/(W^2*t) > 4)
    w2t = (W * W) * t
    f2t = (F * F) * t

    dir_mask = w2t >= 0.25
    if np.any(dir_mask):
        idx = np.where(dir_mask)[0]
        td = t[idx]
        # |js| <= 12.5 gives exp(-pi * 0.25 * 156.25) < 1e-53
        js = _K_HALF  # (NK,)
        w_exp = np.exp(-pi * td[:, None] * (W * W) * (js[None, :] ** 2))  # (ND, NK)

        # Inner sum over jt: S_t(js) = sum_{jt in Z+1/2} exp(-pi * t * (F*(jt + gamma0*js) + dw*W*js)^2)
        # Write alpha = gamma0*js + (W/F)*dw*js = gamma_tot * js
        # Shift jt + alpha to [-0.5, 0.5) by subtracting round(alpha + 0.5) - 0.5?
        # Explicitly: let u0 = (0.5 + alpha) - np.floor(0.5 + alpha) in [0, 1); then {jt + alpha} = {n + u0 : n in Z}.
        alpha = gamma_tot * js  # (NK,)
        u0 = (0.5 + alpha) - np.floor(0.5 + alpha)  # (NK,) in [0, 1)
        # Derivatives wrt lnF, lnW, dw of A = F*(jt + gamma0*js) + dw*W*js:
        #   dA/d(lnF) = F*(jt + gamma0*js) = A - dw*W*js
        #   dA/d(lnW) = dw*W*js
        #   dA/d(dw)  = W*js
        # Let's compute S0 = sum e^{-pi t A^2}, S1 = sum (-2 pi t A) e^{-pi t A^2}, S2 = sum (-2 pi t A^2) e^{-pi t A^2}!
        # Then for a single js:
        #   d(S0)/d(lnF) = S2 - (dw*W*js) * S1
        #   d(S0)/d(lnW) = (dw*W*js) * S1   (plus -2 pi t W^2 js^2 * S0 from outer factor!)
        #   d(S0)/d(dw)  = (W*js) * S1
        ND = idx.shape[0]
        S0 = np.empty((ND, js.shape[0]))
        S1 = np.empty((ND, js.shape[0]))
        S2 = np.empty((ND, js.shape[0]))

        f_hi = (f2t[idx] >= 1.0)
        if np.any(f_hi):
            t_fh = td[f_hi][:, None, None]  # (N1, 1, 1)
            # n in [-6..6] around u0 in [0,1) gives |n+u0| up to 6.5 -> exp(-pi*1*36) < 1e-49
            n_grid = np.arange(-6, 7, dtype=np.float64)[None, None, :]  # (1, 1, 13)
            A = F * (n_grid + u0[None, :, None])  # (1, NK, 13)
            e = np.exp(-pi * t_fh * (A ** 2))
            S0[f_hi] = np.sum(e, axis=2)
            S1[f_hi] = np.sum((-2.0 * pi * t_fh * A) * e, axis=2)
            S2[f_hi] = np.sum((-2.0 * pi * t_fh * (A ** 2)) * e, axis=2)

        f_lo = ~f_hi
        if np.any(f_lo):
            t_fl = td[f_lo][:, None, None]  # (N2, 1, 1)
            # 1D Poisson: sum_{n in Z} exp(-pi t F^2 (n + u0)^2)
            # = (1/(F sqrt(t))) sum_{m in Z} cos(2 pi m u0) exp(-pi m^2 / (F^2 t))
            # Check derivatives wrt shift a = F*u0 (at fixed F, t) and wrt F (at fixed u0):
            #   Wait: S0(F, a) = sum_n exp(-pi t (F*n + a)^2) = (1/(F sqrt(t))) sum_m cos(2 pi m a / F) exp(-pi m^2/(F^2 t))
            #   d(S0)/da = S1 = (1/(F sqrt(t))) sum_m (-2 pi m / F) sin(2 pi m a / F) exp(-pi m^2/(F^2 t))
            #   d(S0)/d(lnF) at fixed u0 = S2_full = S2! Wait: at fixed u0, A = F*(n + u0), so d(S0)/d(lnF)|_{u0} = sum (-2 pi t A^2) e^{-pi t A^2} = S2!!
            #   And differentiating (1/(F sqrt(t))) sum_m cos(2 pi m u0) exp(-pi m^2/(F^2 t)) wrt lnF at fixed u0:
            #   d/d(lnF) [F^{-1} exp(-pi m^2/(F^2 t))] = F^{-1} [-1 + 2 pi m^2/(F^2 t)] exp(-pi m^2/(F^2 t))!
            #   DOUBLE-CHECK that identity! Yes! Because u0 = a/F is held fixed when differentiating wrt F!
            m_g = np.arange(-8, 9, dtype=np.float64)[None, None, :]  # (1, 1, 17)
            inv_f2t = 1.0 / ((F * F) * t_fl)  # (N2, 1, 1)
            em = np.exp(-pi * (m_g ** 2) * inv_f2t)
            ang = 2.0 * pi * m_g * u0[None, :, None]
            c_ang = np.cos(ang)
            s_ang = np.sin(ang)
            pref = 1.0 / (F * np.sqrt(t_fl[:, 0, 0]))[:, None]
            S0[f_lo] = pref * np.sum(c_ang * em, axis=2)
            S1[f_lo] = pref * np.sum((-2.0 * pi * m_g / F) * s_ang * em, axis=2)
            S2[f_lo] = pref * np.sum(c_ang * (-1.0 + 2.0 * pi * (m_g ** 2) * inv_f2t) * em, axis=2)

        val[idx] = np.sum(w_exp * S0, axis=1)
        dlnF[idx] = np.sum(w_exp * (S2 - (dw * W * js[None, :]) * S1), axis=1)
        dlnW[idx] = np.sum(w_exp * ((dw * W * js[None, :]) * S1 - 2.0 * pi * td[:, None] * (W * W) * (js[None, :] ** 2) * S0), axis=1)
        ddw[idx] = np.sum(w_exp * ((W * js[None, :]) * S1), axis=1)

    poi_mask = ~dir_mask
    if np.any(poi_mask):
        idx = np.where(poi_mask)[0]
        tp = t[idx]
        # 2D Poisson:
        # Theta_ts(t) = (1/(F*W*t)) sum_{m1, m2 in Z} (-1)^{m1+m2} exp(-pi/t * (m1^2/F^2 + (m2 - gamma_tot*m1)^2/W^2))
        # Determine needed |m1| max from max(F*sqrt(t)) on poi_mask:
        f_sqt_max = float(np.max(F * np.sqrt(tp)))
        M1 = int(np.ceil(3.5 * f_sqt_max)) + 6
        m1 = np.arange(-M1, M1 + 1, dtype=np.float64)  # (NM1,)
        # For each m1, center m2 around round(gamma_tot * m1):
        c2 = np.round(gamma_tot * m1)
        dm2 = np.arange(-5, 6, dtype=np.float64)  # 1/(W^2*t) > 4 => exp(-pi*4*25) < 1e-136
        # m2 = c2[:, None] + dm2[None, :]
        m2 = c2[:, None] + dm2[None, :]  # (NM1, 11)
        sign = np.where(((m1[:, None] + m2).astype(np.int64) % 2) == 0, 1.0, -1.0)
        q1 = m1[:, None] / F
        q2 = (m2 - gamma_tot * m1[:, None]) / W
        # Check derivatives of Q = q1^2 + q2^2 wrt (lnF, lnW, dw):
        # Recall gamma_tot = gamma0 + (W/F) * dw, so:
        #   q2 = (m2 - gamma0*m1)/W - (dw/F)*m1
        #   dq1/d(lnF) = -q1,         dq2/d(lnF) = +(dw/F)*m1 = dw * q1
        #   dq1/d(lnW) = 0,           dq2/d(lnW) = -(m2 - gamma0*m1)/W = -(q2 + dw*q1)
        #   dq1/d(dw)  = 0,           dq2/d(dw)  = -q1
        # Thus:
        #   dQ/d(lnF) = 2*q1*(-q1) + 2*q2*(dw*q1) = -2*q1^2 + 2*dw*q1*q2
        #   dQ/d(lnW) = -2*q2*(q2 + dw*q1)
        #   dQ/d(dw)  = -2*q1*q2
        # And Theta_ts = (1/(F*W*t)) sum sign * exp(-pi*Q/t), so:
        #   d/d(lnF) gives (-1 - pi/t * dQ/d(lnF))
        #   d/d(lnW) gives (-1 - pi/t * dQ/d(lnW))
        #   d/d(dw)  gives (-pi/t * dQ/d(dw))
        Q = (q1 ** 2 + q2 ** 2).ravel()  # (NM,)
        sgn_flat = sign.ravel()
        dQ_F = (-2.0 * (q1 ** 2) + 2.0 * dw * q1 * q2).ravel()
        dQ_W = (-2.0 * q2 * (q2 + dw * q1)).ravel()
        dQ_dw = (-2.0 * q1 * q2).ravel()

        inv_t = 1.0 / tp[:, None]  # (NP, 1)
        e = sgn_flat[None, :] * np.exp(-pi * Q[None, :] * inv_t)
        pref = 1.0 / (F * W * tp)
        s_val = np.sum(e, axis=1)
        val[idx] = pref * s_val
        dlnF[idx] = pref * np.sum(e * (-1.0 - pi * inv_t * dQ_F[None, :]), axis=1)
        dlnW[idx] = pref * np.sum(e * (-1.0 - pi * inv_t * dQ_W[None, :]), axis=1)
        ddw[idx] = pref * np.sum(e * (-pi * inv_t * dQ_dw[None, :]), axis=1)

    return val, dlnF, dlnW, ddw


def casimir_D_and_grad(U, V, F, W, Z, dw, gamma0=-5.0 / 6.0):
    """
    Returns D and gradient dD/d(ln U, ln V, ln F, ln W, ln Z, dw) using exact Schwinger integral.
    """
    # Scale t by 1 / L_s^2 where L_s = (U*V*W*Z)^0.25 so the peak is always near s = 0
    Ls = (U * V * W * Z) ** 0.25
    t = _T_UNIT / (Ls * Ls)
    w_t = (t ** 5.5) * _DS

    tU, dtU = _theta2_and_dlog((U * U) * t)
    tV, dtV = _theta2_and_dlog((V * V) * t)
    tZ, dtZ = _theta2_and_dlog((Z * Z) * t)
    tTS, dF_ts, dW_ts, ddw_ts = _theta_ts_and_derivs(t, F, W, gamma0, dw)

    base = w_t * tU * tV * tZ * tTS
    D = CAS_PREF * float(np.sum(base))

    # d(theta2(L^2 t))/d(ln L) = 2 * L^2 * t * dt
    gU = CAS_PREF * float(np.sum(w_t * (2.0 * U * U * t * dtU) * tV * tZ * tTS))
    gV = CAS_PREF * float(np.sum(w_t * tU * (2.0 * V * V * t * dtV) * tZ * tTS))
    gZ = CAS_PREF * float(np.sum(w_t * tU * tV * (2.0 * Z * Z * t * dtZ) * tTS))
    gF = CAS_PREF * float(np.sum(w_t * tU * tV * tZ * dF_ts))
    gW = CAS_PREF * float(np.sum(w_t * tU * tV * tZ * dW_ts))
    gdw = CAS_PREF * float(np.sum(w_t * tU * tV * tZ * ddw_ts))

    return D, np.array([gU, gV, gF, gW, gZ, gdw])


def casimir_D_direct(U, V, F, W, Z, dw, gamma0=-5.0 / 6.0, Rcut=1200.0):
    """Brute-force direct 5D sum for independent verification of Schwinger integral."""
    pref = 128.0 * KAPPA11_SQ * gamma(5.5) / (pi ** 5.5)
    # Build integer bounds
    nu = int(Rcut / U) + 1
    nv = int(Rcut / V) + 1
    nw = int(Rcut / W) + 1
    nz = int(Rcut / Z) + 1
    ju = np.arange(-nu, nu) + 0.5
    jv = np.arange(-nv, nv) + 0.5
    js = np.arange(-nw, nw) + 0.5
    jz = np.arange(-nz, nz) + 0.5
    # Sum over js, jt first
    total = 0.0
    u2 = (U * ju) ** 2
    v2 = (V * jv) ** 2
    z2 = (Z * jz) ** 2
    # 3D sum array for u2+v2+z2 <= Rcut^2
    uvz2 = (u2[:, None, None] + v2[None, :, None] + z2[None, None, :]).ravel()
    uvz2 = uvz2[uvz2 <= Rcut * Rcut]
    for s_val in js:
        w2 = (W * s_val) ** 2
        if w2 > Rcut * Rcut:
            continue
        rem = sqrt(Rcut * Rcut - w2)
        shift = gamma0 * s_val + (W / F) * dw * s_val
        kt_min = int(np.floor(-rem / F - shift - 0.5))
        kt_max = int(np.ceil(rem / F - shift - 0.5))
        jt = np.arange(kt_min, kt_max + 1) + 0.5
        ft2 = (F * (jt + shift)) ** 2
        for f2 in ft2:
            b2 = uvz2 + w2 + f2
            m = b2 <= Rcut * Rcut
            if np.any(m):
                total += float(np.sum(b2[m] ** (-5.5)))
    return pref * total


def V_ref_and_grad(y, n1, n2, g_eff, k_wall=1.0, gamma0=-5.0 / 6.0):
    """
    Evaluate dimensionless Planck-unit potential V_ref / M_4^4 = (16 * kappa_11^2 / prod(L)) * E_ref
    at y = [ln X, ln Y, ln U, ln V, ln F, ln W, ln Z, dx, dy, dw] (with b = 0).
    Returns (V, grad_V_wrt_y, info_dict).
    """
    L = np.exp(y[:7])
    X, Y, U, V, F, W, Z = L
    dx, dy, dw = y[7], y[8], y[9]

    a = 4.0 * F / (X * Y)
    lB = 8.0 * Q_FLUX / (U * V * F * Z)
    r1 = Q_FLUX * n1 / (X * V * W * Z)
    r2 = Q_FLUX * n2 / (Y * U * W * Z)
    r3 = Q_FLUX * g_eff / (X * Y * F * Z)

    # Terms in E_ref:
    t_lock = a - lB
    t1 = r1 - lB * dw * dx
    t2 = r2 + lB * dw * dy
    t3 = r3 - lB * dx * dy
    E_wall = (2.0 * Q_FLUX * (k_wall ** 2)) / (3.0 * Z * (X * U) ** 2)

    D, gD = casimir_D_and_grad(U, V, F, W, Z, dw, gamma0=gamma0)

    E = (0.25 * (t_lock ** 2)
         + 0.25 * (lB ** 2) * (dx * dx + dy * dy + dw * dw)
         + 0.25 * (t1 ** 2) + 0.25 * (t2 ** 2) + 0.25 * (t3 ** 2)
         + E_wall - D)

    # Exact gradients of E w.r.t. y = [lnX, lnY, lnU, lnV, lnF, lnW, lnZ, dx, dy, dw]:
    # Log-derivatives of a, lB, r1, r2, r3, E_wall:
    da = a * np.array([-1., -1., 0., 0., 1., 0., 0.])
    dlB = lB * np.array([0., 0., -1., -1., -1., 0., -1.])
    dr1 = r1 * np.array([-1., 0., 0., -1., 0., -1., -1.])
    dr2 = r2 * np.array([0., -1., -1., 0., 0., -1., -1.])
    dr3 = r3 * np.array([-1., -1., 0., 0., -1., 0., -1.])
    dEw = E_wall * np.array([-2., 0., -2., 0., 0., 0., -1.])

    gE_L = (0.5 * t_lock * (da - dlB)
            + 0.5 * lB * (dx * dx + dy * dy + dw * dw) * dlB
            + 0.5 * t1 * (dr1 - dw * dx * dlB)
            + 0.5 * t2 * (dr2 + dw * dy * dlB)
            + 0.5 * t3 * (dr3 - dx * dy * dlB)
            + dEw)
    gE_L[2:] -= gD[:5]

    gE_dx = 0.5 * (lB ** 2) * dx - 0.5 * t1 * lB * dw - 0.5 * t3 * lB * dy
    gE_dy = 0.5 * (lB ** 2) * dy + 0.5 * t2 * lB * dw - 0.5 * t3 * lB * dx
    gE_dw = 0.5 * (lB ** 2) * dw - 0.5 * t1 * lB * dx + 0.5 * t2 * lB * dy - gD[5]

    gE = np.r_[gE_L, gE_dx, gE_dy, gE_dw]

    vol7 = (X * Y * U * V * F * W * Z) / 16.0
    pref = KAPPA11_SQ / vol7  # V / M_4^4 = pref * E
    V4 = pref * E
    gV = pref * gE
    gV[:7] -= V4  # because d(ln pref)/d(ln L_i) = -1

    # Also compute d^2 E / db^2 at b = 0:
    # E_ref(b) = 0.25*(r3 + 16*q*b^2/(XYFZ) - lB*dx*dy)^2 + 32*q*b^2/(Z*X^2*Y^2)
    # => d^2 E / db^2 |_{b=0} = 64*q/(Z*X^2*Y^2) + 16*q/(XYFZ) * t3
    d2E_db2 = 64.0 * Q_FLUX / (Z * (X * Y) ** 2) + 16.0 * Q_FLUX * t3 / (X * Y * F * Z)

    return V4, gV, {'E': E, 'D': D, 'a': a, 'lB': lB, 'vol7': vol7, 'd2E_db2': d2E_db2, 'pref': pref}


def solve_sector(n1, n2, g_eff, y_init, k_wall=1.0, gamma0=-5.0 / 6.0):
    """Solve grad(V_ref/M_4^4) = 0 to machine precision using Newton/least_squares on scaled grad."""
    # Scale residual by 1 / (pref * D) so it is dimensionless O(1)!
    def res(y):
        V4, gV, info = V_ref_and_grad(y, n1, n2, g_eff, k_wall=k_wall, gamma0=gamma0)
        scale = info['pref'] * info['D']
        return gV / scale

    sol = least_squares(res, y_init, method='lm', xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=400)
    V4, gV, info = V_ref_and_grad(sol.x, n1, n2, g_eff, k_wall=k_wall, gamma0=gamma0)
    err = float(np.max(np.abs(gV)) / (info['pref'] * info['D']))
    return sol.x, V4, err, info


def compute_hessian(y, n1, n2, g_eff, k_wall=1.0, gamma0=-5.0 / 6.0):
    """Centered finite difference of exact gradient, plus b-mode curvature."""
    n = len(y)
    H = np.zeros((n, n))
    # Use step h = 1e-6 for ln L and 1e-8 for shears (or relative)
    hs = np.array([1e-6] * 7 + [1e-7, 1e-7, 1e-7])
    for i in range(n):
        yp = y.copy(); yp[i] += hs[i]
        ym = y.copy(); ym[i] -= hs[i]
        _, gp, _ = V_ref_and_grad(yp, n1, n2, g_eff, k_wall, gamma0)
        _, gm, _ = V_ref_and_grad(ym, n1, n2, g_eff, k_wall, gamma0)
        H[:, i] = (gp - gm) / (2.0 * hs[i])
    H = 0.5 * (H + H.T)
    V4, _, info = V_ref_and_grad(y, n1, n2, g_eff, k_wall, gamma0)
    H_full = np.zeros((n + 1, n + 1))
    H_full[:n, :n] = H
    H_full[n, n] = info['pref'] * info['d2E_db2']
    return H_full, V4, info


if __name__ == "__main__":
    # 1. Verify Casimir Schwinger integral against direct 5D sum and finite-difference gradient
    L0 = np.array([1.68236e6, 8276.37, 185.307, 122.617, 1243.52, 93.2368, 196.492])
    dw0 = -6.04e-4
    D_sw, gD_sw = casimir_D_and_grad(L0[2], L0[3], L0[4], L0[5], L0[6], dw0)
    D_dir = casimir_D_direct(L0[2], L0[3], L0[4], L0[5], L0[6], dw0, Rcut=800.0)
    print(f"Casimir check: Schwinger = {D_sw:.12e}, Direct(R=800) = {D_dir:.12e}, rel diff = {(D_sw - D_dir)/D_sw:.3e}")

    # Gradient against finite differences, at a point moved off the minimum (at the minimum every component is close
    # to zero, so a relative error there measures only rounding)
    y_test = np.r_[np.log(L0) + 0.02 * np.array([1, -1, 1, 1, -1, 1, -1]), 8.83e-8, 9.95e-6, dw0]
    V_t, gV_t, _ = V_ref_and_grad(y_test, 2/3, 2/3, 79966)
    max_gerr = 0.0
    for i in range(10):
        h = 1e-5 if i < 7 else 1e-8
        yp = y_test.copy(); yp[i] += h
        ym = y_test.copy(); ym[i] -= h
        Vp, _, _ = V_ref_and_grad(yp, 2/3, 2/3, 79966)
        Vm, _, _ = V_ref_and_grad(ym, 2/3, 2/3, 79966)
        fd = (Vp - Vm) / (2 * h)
        rel = abs(fd - gV_t[i]) / np.max(np.abs(gV_t[:7] if i < 7 else gV_t[i:i+1]))
        max_gerr = max(max_gerr, rel)
        print(f"  component {i}: exact {gV_t[i]:+.8e}, finite difference {fd:+.8e}")
    print(f"Exact gradient vs finite differences: largest error {max_gerr:.3e} (lengths: of the largest length component)")

    # 2. Control tests from main.tex!
    print("\n=== CONTROL TESTS (main.tex) ===")
    y_star, V_star, err, info = solve_sector(2/3, 2/3, 79966, y_test)
    L_star = np.exp(y_star[:7])
    M4 = sqrt(info['vol7'] / KAPPA11_SQ)
    print(f"g=79968 (g_eff=79966): V/M4^4 = {V_star:.6e} (paper: 7.02e-35), err={err:.2e}")
    print(f"  L  = {L_star}")
    print(f"  sh = ({y_star[7]:.4e}, {y_star[8]:.4e}, {y_star[9]:.4e})")
    print(f"  M4 = {M4:.4e} (paper: 1.93e+07), a/lB = {info['a']/info['lB']:.6f} (paper: 0.99946)")
    H, _, _ = compute_hessian(y_star, 2/3, 2/3, 79966)
    eigs = np.linalg.eigvalsh(H / V_star)
    print(f"  Hessian/V_min eigenvalues (first 6): {np.round(eigs[:6], 2)} (paper: 16.3, 109, 853, 2050, ...)")
    print(f"  b-mode curvature / V_min: {H[10,10]/V_star:.4e}")

    for g_val, label in [(79976, "paper rise +4.55e-36"), (79856, "paper -1.15e-36"), (79864, "paper +4.42e-36")]:
        ge = g_val - 2  # since p'_1 = p'_2 = -4, c_0 = -8 => p'_1*p'_2/c_0 = -2
        ys, Vs, er, _ = solve_sector(2/3, 2/3, ge, y_star)
        H2, _, _ = compute_hessian(ys, 2/3, 2/3, ge)
        ev2 = np.linalg.eigvalsh(H2)
        extra = f", delta = {Vs - V_star:+.4e}" if g_val == 79976 else ""
        print(f"g={g_val} (g_eff={ge}): V/M4^4 = {Vs:+.6e}{extra}  [{label}]  min_eig(H)={ev2[0]:+.3e} err={er:.1e}")
