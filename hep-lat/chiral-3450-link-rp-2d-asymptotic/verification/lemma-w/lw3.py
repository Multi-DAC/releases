"""Lemma W in 2D, check T7: strip widths and sup constants for the Fourier bounds on Omega's coefficients.

  M1(d) := sup_{k0 real, |Im k1| = d} |Omega|  -> |c_(0,m)| = |c_(m,0)| <= M1(d) e^{-d |m|}   (one-variable contour shift)
  M2(d) := sup_{|Im k0| = |Im k1| = d} |Omega| -> |c_(m0,m1)| <= M2(d) e^{-d(|m0| + |m1|)}  (both shifted)
Omega is analytic wherever N.N != 0 (the square root continued from N.N > 0 on the real torus); the script also prints
min |N.N| and min Re N.N on each surface (Re N.N > 0 there means the principal branch is the continued one).
Each sup is a grid max refined by Nelder-Mead from the 20 best grid points (a ceiling needs an adversary).
Run: OPENBLAS_NUM_THREADS=1 python -B lw3.py > out-lw3.log
"""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lw1  # noqa: E402


def NN(k0, k1):
    N, _, _ = lw1.Nfull(k0, k1)
    return np.einsum("i...,i...->...", N, N)


def surface(d, both, K=768):
    g = 2 * np.pi * np.arange(K) / K
    A, B = np.meshgrid(g, g, indexing="ij")
    best = []
    vals = {}
    for s0 in ((1, -1) if both else (0,)):
        for s1 in (1, -1):
            k0 = A + 1j * s0 * d
            k1 = B + 1j * s1 * d
            om = np.abs(lw1.Omega(k0, k1))
            nn = NN(k0, k1)
            vals[(s0, s1)] = (om.max(), np.abs(nn).min(), nn.real.min())
            idx = np.argsort(om.ravel())[-20:]
            for i in idx:
                best.append((om.ravel()[i], A.ravel()[i], B.ravel()[i], s0, s1))
    M = max(v[0] for v in vals.values())
    for _, a, b, s0, s1 in best:
        f = lambda x: -abs(lw1.Omega(x[0] + 1j * s0 * d, x[1] + 1j * s1 * d))  # noqa: E731
        r = minimize(f, [a, b], method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-14})
        M = max(M, -r.fun)
    return M, min(v[1] for v in vals.values()), min(v[2] for v in vals.values())


def main():
    print("T7 one-variable strip (k0 real, Im k1 = +-d): M1(d); actual max_m |c_(0,m)| e^{d m} over m = 8..32 even")
    for d in (0.5, 0.6, 0.7, 0.75, 0.8, 0.82):
        M1, mn, mr = surface(d, False)
        act = max(abs(lw1.cm(0, m).real) * np.exp(d * m) for m in range(8, 34, 2))
        print(f"T7  d={d:.2f}: M1 = {M1:.4e}   min|N.N| = {mn:.3e}  min Re N.N = {mr:+.3e}   max_m |c_(0,m)| e^(d m) = {act:.4e}"
              f"  {'OK' if act <= M1 else 'VIOLATED'}")
    print("T7 polystrip (Im k0 = +-d, Im k1 = +-d): M2(d); actual max over 8 <= m0, m1 <= 24 of |c| e^{d(m0+m1)}")
    for d in (0.3, 0.4, 0.5, 0.55, 0.6):
        M2, mn, mr = surface(d, True)
        act = max(abs(lw1.cm(a, b).real) * np.exp(d * (a + b)) for a in range(8, 26, 4) for b in range(8, 26, 4))
        print(f"T7  d={d:.2f}: M2 = {M2:.4e}   min|N.N| = {mn:.3e}  min Re N.N = {mr:+.3e}   max |c| e^(d|m|) = {act:.4e}"
              f"  {'OK' if act <= M2 else 'VIOLATED'}")
    # the explicit bounds at the chosen widths, against the measured sups
    d1, d2 = 0.7, 0.4
    M1 = surface(d1, False)[0]
    M2 = surface(d2, True)[0]
    print(f"T7 chosen: d1 = {d1}, M1 = {M1:.4e};  d2 = {d2}, M2 = {M2:.4e}")
    for L in (8, 12, 16, 24, 32):
        x1, x2 = np.exp(-d1 * L), np.exp(-d2 * L)
        b_axis = 2 * M1 * x1 / (1 - x1)                       # sum over l != 0 on one axis, both signs
        b_off = M2 * (2 * x2 / (1 - x2)) ** 2                 # l0 != 0 and l1 != 0
        SC = 50 * (2 * b_axis + b_off)                        # sup|C| <= 50 sum_{l != 0} |c_{Ll}|
        BW0 = 24 * M1 * (-np.log(1 - x1))                     # |W_0| <= 24 sum_{l>=1} |c_(0,Ll)| / l
        # |W_1| <= 12 sum_{l0 != 0} sum_{l1} 2|c_{Ll}|/|l0|: the l1 = 0 row (c_(m,0) = c_(0,m)) plus the off-axis rows
        BW1 = 48 * M1 * (-np.log(1 - x1)) + 48 * M2 * (-np.log(1 - x2)) * (2 * x2 / (1 - x2))
        print(f"T7 L={L:2d}: bound sup|C| <= {SC:.3e}   bound sup|W_0| <= {BW0:.3e}   bound sup|W_1| <= {BW1:.3e}")


if __name__ == "__main__" and len(sys.argv) == 1:
    main()


def interior():
    """min Re N.N over the closed strip (k0 real, 0 <= |Im k1| <= 0.75) and polystrip (|Im k0|, |Im k1| <= 0.4)."""
    K = 384
    g = 2 * np.pi * np.arange(K) / K
    A, B = np.meshgrid(g, g, indexing="ij")
    m1 = min(NN(A, B + 1j * t).real.min() for t in np.linspace(-0.7, 0.7, 57))
    m2 = min(NN(A + 1j * s, B + 1j * t).real.min() for s in np.linspace(-0.4, 0.4, 33) for t in np.linspace(-0.4, 0.4, 33))
    print(f"T7 interior: min Re N.N on the strip |Im k1| <= 0.7 (k0 real) = {m1:+.4e};  on the polystrip |Im| <= 0.4 = {m2:+.4e}"
          f"  ({'principal branch = continued branch on both' if min(m1, m2) > 0 else 'CHECK BRANCH'})")


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "interior":
    interior()
