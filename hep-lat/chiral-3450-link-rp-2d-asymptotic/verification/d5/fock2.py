"""D5 analytic, step 1: the Fock form of |Zbar(h1)| and its comparison with exact transport and with Zflat.

For each species s = (q, chi) and column k1 = (2 pi n1 + pi + q h1)/L:
  F(k1)     := mean over k0 of log|f(k0, k1)|           (column log-modulus density; |f|^2 = (|N| + N3)/(2|N|))
  kappa(k1) := asinh(sin k1);  the left factor has its zero at k0 = i kappa when b < 0 there (south branch)
  beta_g    := loop phase of g = f / zeta, zeta = 1 - e^{kappa} e^{i k0}   (beta of f if no zero)
Fock form:  Z(h0, h1) = const(h1) * prod_s y_s^{chi c_s} * prod_{s, n1} Fock,   y_s = e^{i q_s h0},
            c_s = sum_{n1} (beta_g / 2pi + [kappa > 0 and zero]),
            Fock = (1 + e^{-L|kappa|} y^{-chi sgn kappa})   for columns with the zero, 1 otherwise,
            |const(h1)| = exp(L sum_{s, n1} F).
So |Zbar(h1)| = exp(L sum F) * T(h1), T = |h0-average of e^{i C h0} prod Fock|, C = sum_s chi q_s c_s (an integer up to
the closure defect). Printed:
  (a) |Zbar|_Fock against |Zbar| from exact transport (fock_check.logZ_exact), L = 8, 12, 16: residual vs e^{-L delta};
  (b) C(h1) - round(C(h1)): the closure defect;
  (c) r_L(h1) := |Zbar|_Fock / Zflat, normalised; L^2 (r_L - 1) against L, and the predicted rho_2 / L^2.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fock_check as fc  # noqa: E402

M = fc.M
SPECIES = fc.SPECIES


def has_zero(k1):
    kap = np.arcsinh(np.sin(k1))
    b = 2 - np.cosh(kap) - np.cos(k1) - M
    return b < 0


def column_data(k1, Mg=4096):
    """F, kappa, zero?, beta_g for one column (left factor)."""
    kg = 2 * np.pi * np.arange(Mg) / Mg
    la = fc.logabs_f(kg, k1)
    g = fc.dgam(kg, k1)
    kap = float(np.arcsinh(np.sin(k1)))
    z = has_zero(k1)
    if z:
        a = np.exp(kap)
        w = a * np.exp(1j * kg)
        la = la - np.log(np.abs(1 - w))
        g = g + np.real(w / (1 - w))
    F = np.mean(la) + (max(0.0, kap) if z else 0.0)
    beta_g = 2 * np.pi * np.mean(g)
    # Fourier decay rate of the smooth remainder (analyticity width of g)
    c = np.abs(np.fft.rfft(g)) / Mg
    j = np.arange(len(c))
    sel = (c > 1e-9 * c.max()) & (j > 4)
    rate = -np.polyfit(j[sel][:200], np.log(c[sel][:200]), 1)[0] if sel.sum() > 10 else np.inf
    return F, kap, z, beta_g, rate


def zbar_fock(L, hgrid, nh0=4096, return_parts=False):
    out = np.zeros(len(hgrid))
    defect = np.zeros(len(hgrid))
    logvac = np.zeros(len(hgrid))
    minrate = np.inf
    h0 = 2 * np.pi * np.arange(nh0) / nh0
    for i, h1 in enumerate(hgrid):
        lv = 0.0
        C = 0.0
        logfock = np.zeros(nh0, dtype=complex)
        for q, chi in SPECIES:
            cs = 0.0
            for n1 in range(L):
                k1 = (2 * np.pi * n1 + np.pi + q * h1) / L
                k1 = (k1 + np.pi) % (2 * np.pi) - np.pi
                F, kap, z, bg, rate = column_data(k1)
                minrate = min(minrate, rate)
                lv += L * F
                cs += bg / (2 * np.pi) + (1.0 if (z and kap > 0) else 0.0)
                if z:
                    sgn = -chi * (1 if kap > 0 else -1)
                    logfock += np.log1p(np.exp(-L * abs(kap)) * np.exp(1j * sgn * q * h0))
            C += chi * q * cs
        Cr = np.rint(C)
        defect[i] = C - Cr
        T = np.abs(np.mean(np.exp(1j * Cr * h0 + logfock)))
        logvac[i] = lv
        out[i] = lv + np.log(T)
    if return_parts:
        return out, defect, minrate, logvac
    return out, defect, minrate


def zflat(h1):
    return fc.d5.w_flat(np.atleast_1d(h1), "none")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "a"
    if mode == "a":
        Nf = 128
        hg = (np.arange(Nf) + 0.5) * 2 * np.pi / Nf
        for L in (8, 12, 16):
            lf, dfc, rate = zbar_fock(L, hg)
            tots = np.zeros((Nf, Nf), dtype=complex)
            for i1, h1 in enumerate(hg):
                for q, chi in SPECIES:
                    lz, _ = fc.logZ_exact(L, q, chi, hg, h1, Nf)
                    tots[i1] += lz
            ex = np.log(np.abs(np.mean(np.exp(tots - np.max(tots.real)), axis=1))) + np.max(tots.real)
            # exact transport averages over the Nf-point h0 grid; Fock over nh0 points: compare up to one constant
            d = lf - ex
            d = d - np.median(d)
            wts = np.exp(ex - ex.max())
            print(f"(a) L={L:<3} max|log ratio| {np.max(np.abs(d)):.2e}  weighted L1 {np.sum(wts*np.abs(np.expm1(d)))/np.sum(wts):.2e}"
                  f"  closure |C - round C| max {np.max(np.abs(dfc)):.2e}  min Fourier rate {rate:.3f}  e^(-L*rate) {np.exp(-L*rate):.1e}")
    elif mode == "c":
        Nf = 256
        hg = (np.arange(Nf) + 0.5) * 2 * np.pi / Nf
        zf = zflat(hg)
        for L in [int(x) for x in sys.argv[2:]]:
            lf, dfc, rate = zbar_fock(L, hg)
            lr = lf - np.log(zf)
            # normalise by the Zflat-weighted mean of the ratio (lambda)
            r = np.exp(lr - lr.max())
            lam = np.sum(r * zf) / np.sum(zf)
            dev = r / lam - 1
            # L1-optimal real lambda: weighted median of r/zf with weights zf (D5 minimises over complex c)
            ratio = r / zf
            o = np.argsort(ratio)
            cw = np.cumsum(zf[o]) / np.sum(zf)
            lam_med = ratio[o][np.searchsorted(cw, 0.5)]
            D5_med = np.sum(np.abs(r - lam_med * zf)) / np.sum(lam_med * zf)
            D5_l1 = np.sum(np.abs(dev) * zf) / np.sum(zf)
            print(f"    L1 with median lambda (D5's statistic): {D5_med:.4e}  L^2 x {D5_med*L*L:.4f}")
            np.save(f"rL_{L}.npy", np.vstack([hg, dev]))
            print(f"(c) L={L:<4} closure {np.max(np.abs(dfc)):.1e}  L1 dev (lambda = weighted mean) {D5_l1:.4e}  L^2 x {D5_l1*L*L:.4f}"
                  f"  sup {np.max(np.abs(dev)):.3e}  L^2 sup {np.max(np.abs(dev))*L*L:.2f}", flush=True)
