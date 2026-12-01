"""Lemma W in 2D, check T9: certified M1, M2 and min Re N.N (replaces T7's grid sups as upper bounds).

Everything is a polynomial in c_mu = cos k_mu (s_mu^2 = 1 - c_mu^2), with M = 7/10 exact:
  P   = (3 - M - c0 - c1)^2 + 1 - c0^2 - c1^2             (N_3 = b(2+b) + s0^2 + s1^2, b = 2 - c0 - c1 - M)
  F   = N.N = 4 (1 - c0^2) + 4 (1 - c1^2) + P^2
  T   = N.(d0 N x d1 N) = -4 c0 (1 - c1^2)(6 - 2M - 2 c0) - 4 c1 (1 - c0^2)(6 - 2M - 2 c1) + 4 c0 c1 P
  Omega = -(1/2) T / F^{3/2}.
Surfaces (real parameters x0, x1 in [0, 2pi], fixed imaginary parts):
  S1: k0 = x0, k1 = x1 +- 0.7 i       (the one-variable contour for c_(0,m); M1 and min Re F)
  S2: k0 = x0 +- 0.4 i, k1 = x1 +- 0.4 i (the distinguished boundary of the polystrip; M2 and min Re F)
Interior: Re F is harmonic in each k_mu separately (F is holomorphic in each), so on the closed strip
{k0 real, |Im k1| <= 0.7} its minimum is on S1, and on the closed polystrip {|Im k_mu| <= 0.4} on S2 (minimum principle
on the annulus, one variable at a time). So Re F > 0 on S1, S2 gives Re F > 0 on the closed (poly)strip, hence
F != 0, Omega analytic, and the principal branch of F^{3/2} is the one continued from F > 0 on the real torus.
Certificate on each box of half-width r = pi/K about a centre c (Taylor in the real x, integral remainder):
  |g(c + D) - g(c) - grad g(c).D| <= (1/2) r^2 (H00 + 2 H01 + H11), with
  d_{x0} g = -s0 g_{c0}, d_{x0}^2 g = -c0 g_{c0} + s0^2 g_{c0c0}, d_{x0} d_{x1} g = s0 s1 g_{c0c1}, and
  H's from coefficient majorants with |c_mu|, |s_mu| <= cosh(Im k_mu) =: Y_mu.
Then Re F(p) >= Re F(c) - r(|Re F_x0(c)| + |Re F_x1(c)|) - R_F; |F(p)| >= max(that, |F(c)| - e_F);
|T(p)| <= |T(c)| + e_T; |Omega(p)| <= (1/2)(|T(c)| + e_T) / LB_F^{3/2}. A relative pad of 1e-9 covers rounding.
Run: OPENBLAS_NUM_THREADS=1 python -B lw5.py [K] > out-lw5.log   (K = 4096 by default)
"""
import sys
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

c0, c1 = sp.symbols("c0 c1")
Mq = sp.Rational(7, 10)
P = sp.expand((3 - Mq - c0 - c1) ** 2 + 1 - c0 ** 2 - c1 ** 2)
F = sp.expand(4 * (1 - c0 ** 2) + 4 * (1 - c1 ** 2) + P ** 2)
T = sp.expand(-4 * c0 * (1 - c1 ** 2) * (6 - 2 * Mq - 2 * c0) - 4 * c1 * (1 - c0 ** 2) * (6 - 2 * Mq - 2 * c1)
              + 4 * c0 * c1 * P)
PAD = 1e-9


def maj(expr, Y0, Y1):
    """sum |a_ij| Y0^i Y1^j: an upper bound of |expr| for |c0| <= Y0, |c1| <= Y1."""
    poly = sp.Poly(expr, c0, c1)
    return float(sum(abs(a) * Y0 ** i * Y1 ** j for (i, j), a in zip(poly.monoms(), poly.coeffs())))


def hess_sum(g, Y0, Y1):
    g0, g1 = sp.diff(g, c0), sp.diff(g, c1)
    H00 = Y0 * maj(g0, Y0, Y1) + Y0 ** 2 * maj(sp.diff(g0, c0), Y0, Y1)
    H11 = Y1 * maj(g1, Y0, Y1) + Y1 ** 2 * maj(sp.diff(g1, c1), Y0, Y1)
    H01 = Y0 * Y1 * maj(sp.diff(g0, c1), Y0, Y1)
    return H00 + 2 * H01 + H11


def lam(g):
    return sp.lambdify((c0, c1), g, "numpy"), sp.lambdify((c0, c1), sp.diff(g, c0), "numpy"), \
        sp.lambdify((c0, c1), sp.diff(g, c1), "numpy")


Ff, F0, F1 = lam(F)
Tf, T0, T1 = lam(T)


def sanity():
    import lw1
    rng = np.random.default_rng(1)
    k0 = rng.uniform(0, 2 * np.pi, 200) + 1j * rng.uniform(-0.8, 0.8, 200)
    k1 = rng.uniform(0, 2 * np.pi, 200) + 1j * rng.uniform(-0.8, 0.8, 200)
    om_poly = -0.5 * Tf(np.cos(k0), np.cos(k1)) / Ff(np.cos(k0), np.cos(k1)) ** 1.5
    N, _, _ = lw1.Nfull(k0, k1)
    nn = np.einsum("i...,i...->...", N, N)
    print(f"T9 sanity: max|F_poly - N.N| = {np.max(np.abs(Ff(np.cos(k0), np.cos(k1)) - nn)):.1e};  "
          f"max|Omega_poly - lw1.Omega| = {np.max(np.abs(om_poly - lw1.Omega(k0, k1))):.1e}  (200 random complex points)")


def surface(y0s, y1s, K):
    """Certified sup|Omega| and min Re F over the union of surfaces Im k0 = y0, Im k1 = y1 (y0 in y0s, y1 in y1s)."""
    Y0, Y1 = np.cosh(max(abs(y) for y in y0s)), np.cosh(max(abs(y) for y in y1s))
    RF = 0.5 * (np.pi / K) ** 2 * hess_sum(F, Y0, Y1)
    RT = 0.5 * (np.pi / K) ** 2 * hess_sum(T, Y0, Y1)
    r = np.pi / K
    x = (np.arange(K) + 0.5) * 2 * np.pi / K
    sup_cert, sup_grid, min_cert, min_grid = 0.0, 0.0, np.inf, np.inf
    for y0 in y0s:
        for y1 in y1s:
            k1 = x[None, :] + 1j * y1
            C1, S1 = np.cos(k1), np.sin(k1)
            for i in range(0, K, 128):
                k0 = x[i:i + 128, None] + 1j * y0
                C0, S0 = np.cos(k0), np.sin(k0)
                f = Ff(C0, C1)
                fx0, fx1 = -S0 * F0(C0, C1), -S1 * F1(C0, C1)
                t = Tf(C0, C1)
                tx0, tx1 = -S0 * T0(C0, C1), -S1 * T1(C0, C1)
                lb_re = f.real - r * (np.abs(fx0.real) + np.abs(fx1.real)) - RF
                lb_abs = np.abs(f) - r * (np.abs(fx0) + np.abs(fx1)) - RF
                lb = np.maximum(lb_re, lb_abs) * (1 - PAD)
                ub_t = (np.abs(t) + r * (np.abs(tx0) + np.abs(tx1)) + RT) * (1 + PAD)
                min_cert = min(min_cert, lb_re.min() * (1 - PAD) if lb_re.min() > 0 else lb_re.min() * (1 + PAD))
                min_grid = min(min_grid, f.real.min())
                if lb.min() <= 0:
                    sup_cert = np.inf
                else:
                    sup_cert = max(sup_cert, float(np.max(0.5 * ub_t / lb ** 1.5)))
                sup_grid = max(sup_grid, float(np.max(0.5 * np.abs(t) / np.abs(f) ** 1.5)))
    return sup_cert, sup_grid, min_cert, min_grid, RF, RT


def main():
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 4096
    sanity()
    print(f"T9 K = {K} boxes per side, half-width r = pi/K = {np.pi / K:.3e}")
    M1c, M1g, m1c, m1g, RF1, RT1 = surface((0.0,), (0.7, -0.7), K)
    print(f"T9 S1 (k0 real, Im k1 = +-0.7): sup|Omega| certified <= {M1c:.6f} (centre max {M1g:.6f});"
          f"  min Re N.N certified >= {m1c:+.6f} (centre min {m1g:+.6f});  remainders R_F = {RF1:.2e}, R_T = {RT1:.2e}")
    M2c, M2g, m2c, m2g, RF2, RT2 = surface((0.4, -0.4), (0.4, -0.4), K)
    print(f"T9 S2 (Im k0 = +-0.4, Im k1 = +-0.4): sup|Omega| certified <= {M2c:.6f} (centre max {M2g:.6f});"
          f"  min Re N.N certified >= {m2c:+.6f} (centre min {m2g:+.6f});  remainders R_F = {RF2:.2e}, R_T = {RT2:.2e}")
    ok = m1c > 0 and m2c > 0
    print(f"T9 {'Re N.N > 0 on both closed (poly)strips: Omega analytic there, principal branch = continued branch' if ok else 'POSITIVITY NOT CERTIFIED'}")
    d1, d2 = 0.7, 0.4
    for L in (8, 12, 16, 24, 32):
        x1, x2 = np.exp(-d1 * L), np.exp(-d2 * L)
        SC = 50 * (2 * (2 * M1c * x1 / (1 - x1)) + M2c * (2 * x2 / (1 - x2)) ** 2)
        BW0 = 24 * M1c * (-np.log(1 - x1))
        BWoff = 96 * M2c * x2 * (-np.log(1 - x2)) / (1 - x2)
        print(f"T9 L={L:2d}: with certified M1, M2: sup|C| <= {SC:.3e}   sup|W_0| <= {BW0:.3e}   sup|W^off| <= {BWoff:.3e}")


if __name__ == "__main__":
    main()
