"""D5 analytic, step 2: the leading coefficient rho_2(h1), from the Fock form, and three identities the proof uses.

 S6 bosonisation:  exp(sum_s -pi B2(x_s)) T_cont(h1) / Zflat(h1) is constant in h1   (x_s = {1/2 + q_s h1 / 2pi}).
 S7 vacuum:        L sum_{n1} F(k1n) = const + sum_s [-pi B2(x_s) + (2 pi^3 / 3 L^2) B4(x_s)] + O(L^-4).
 S8 dispersion:    log T_lat - log T_cont = (8 pi^3 / 3 L^2) <sum_exc |r|^3> + O(L^-4),
                   lattice weights e^{-L asinh|sin k1|}, continuum e^{-2 pi |r|}, k1 = 2 pi r / L, same modes and charge C.
 Then rho_2(h1) = (2 pi^3/3) [sum_s B4(x_s) + 4 <sum_exc |r|^3>], and r_L(h1) = lambda (1 + rho_2/L^2 + O(L^-4)).
 A_inf := lim L^2 D5 is the Zflat-weighted L1 deviation of rho_2 (lambda = weighted mean; also the L1-optimal lambda).
Usage: python -B fock3.py L [L ...]
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fock2 as f2  # noqa: E402

SPECIES = f2.SPECIES
B2 = lambda x: x * x - x + 1 / 6
B4 = lambda x: x ** 4 - 2 * x ** 3 + x * x - 1 / 30


def parts(L, h1, nh0=1024, eps=1e-5):
    h0 = 2 * np.pi * np.arange(nh0) / nh0
    lv = 0.0
    C = 0.0
    lf_lat = np.zeros(nh0, dtype=complex)
    lf_con = {e: np.zeros(nh0, dtype=complex) for e in (-eps, 0.0, eps)}
    vac_c = 0.0
    b4 = 0.0
    for q, chi in SPECIES:
        th = np.pi + q * h1
        x = (th / (2 * np.pi)) % 1.0
        vac_c += -np.pi * B2(x)
        b4 += B4(x)
        cs = 0.0
        for n1 in range(L):
            k1 = (2 * np.pi * n1 + th) / L
            k1 = (k1 + np.pi) % (2 * np.pi) - np.pi
            r = k1 * L / (2 * np.pi)
            F, kap, z, bg, _ = f2.column_data(k1)
            lv += L * F
            cs += bg / (2 * np.pi) + (1.0 if (z and kap > 0) else 0.0)
            if z:
                sgn = -chi * (1 if kap > 0 else -1)
                ph = np.exp(1j * sgn * q * h0)
                lf_lat += np.log1p(np.exp(-L * abs(kap)) * ph)
                for e in lf_con:
                    lf_con[e] += np.log1p(np.exp(-2 * np.pi * abs(r) + e * abs(r) ** 3) * ph)
        C += chi * q * cs
    Cr = np.rint(C)
    T = lambda lf: np.real(np.mean(np.exp(1j * Cr * h0 + lf)))
    Tl, Tc = T(lf_lat), T(lf_con[0.0])
    dlog = (np.log(T(lf_con[eps])) - np.log(T(lf_con[-eps]))) / (2 * eps)     # <sum_exc |r|^3>
    return dict(lv=lv, vac_c=vac_c, b4=b4, Tl=Tl, Tc=Tc, r3=dlog, defect=C - Cr)


if __name__ == "__main__":
    Nf = 256
    hg = (np.arange(Nf) + 0.5) * 2 * np.pi / Nf
    zf = f2.zflat(hg)
    for L in [int(a) for a in sys.argv[1:]]:
        P = [parts(L, h) for h in hg]
        lv = np.array([p["lv"] for p in P]); vc = np.array([p["vac_c"] for p in P])
        b4 = np.array([p["b4"] for p in P]); Tl = np.array([p["Tl"] for p in P]); Tc = np.array([p["Tc"] for p in P])
        r3 = np.array([p["r3"] for p in P])
        s6 = vc + np.log(Tc) - np.log(zf)
        s7 = lv - vc - 2 * np.pi ** 3 / (3 * L * L) * b4
        s8 = np.log(Tl) - np.log(Tc) - 8 * np.pi ** 3 / (3 * L * L) * r3
        print(f"L={L:<4} S6 ptp {np.ptp(s6):.2e} | S7 ptp {np.ptp(s7):.2e} (x L^4 {np.ptp(s7)*L**4:.2f}) | "
              f"S8 ptp {np.ptp(s8):.2e} (x L^4 {np.ptp(s8)*L**4:.2f}) | min Tc {Tc.min():.3e}", flush=True)
        rho2 = 2 * np.pi ** 3 / 3 * (b4 + 4 * r3)
        lam = np.sum(rho2 * zf) / np.sum(zf)
        A_mean = np.sum(np.abs(rho2 - lam) * zf) / np.sum(zf)
        o = np.argsort(rho2); cw = np.cumsum(zf[o]) / np.sum(zf)
        med = rho2[o][np.searchsorted(cw, 0.5)]
        A_med = np.sum(np.abs(rho2 - med) * zf) / np.sum(zf)
        # direct: L^2 log r_L from the full Fock form, against rho_2
        lr = lv + np.log(Tl) - np.log(zf)
        dirr = L * L * (lr - np.sum(lr * zf) / np.sum(zf))
        print(f"       rho_2: A_inf (weighted-mean lambda) {A_mean:.4f}; (L1-optimal lambda) {A_med:.4f}; "
              f"sup|rho_2 - mean| {np.max(np.abs(rho2 - lam)):.2f}; max |L^2 log r_L - (rho_2 - mean)| {np.max(np.abs(dirr - (rho2 - lam))):.3e}")
        np.save(f"rho2_L{L}.npy", np.vstack([hg, rho2 - lam, dirr]))
