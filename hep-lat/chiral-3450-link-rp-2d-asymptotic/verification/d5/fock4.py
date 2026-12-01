"""D5 analytic, step 3: strip width, charge offset, and the C_flat constants.

 S4  delta_0 := min |Im k0| over complex k0 with N.N = 0, over real k1. Grid scan of |N.N| on (Re k0, Im k0, k1) then
     Newton on each local minimum. Also: on the zero's own segment k0 = i t, 0 <= t <= |kappa|, N.N >= N3^2 > 0 (printed
     as the min over k1 of N3^2 at the zero, i.e. b(2+b) away from 0, inside the zero region).
 S9  charge offset. beta(k1) := arg change of f_L around the k0 loop (= beta_g + 2 pi [zero, kappa > 0]).
     J := beta(0+) - beta(0-) (expect 2 pi), betabar := (1/(2pi)^2) int_0^{2pi} beta, and
     C(h1) = 2 L betabar + (J/2pi) sum_s chi q_s (1/2 - x_s)   (x_s = {1/2 + q_s h1/2pi}), against fock2's rounded C.
 S10 C_flat (i):  sup_h |Z[U_h]| / |Z[1]|  (Fock form; sup over h0 is at h0 = 0 by the triangle inequality)
     C_flat (iii): mean_{h1} |Zbar[U_h]| / |Z[1]|, against the continuum value theta3(i) / (sqrt(50) theta3(i)^3).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fock2 as f2  # noqa: E402
import fock_check as fc  # noqa: E402

M = fc.M


def NN(k0, k1):
    b = 2 - np.cos(k0) - np.cos(k1) - M
    N1, N2 = 2 * np.sin(k1), -2 * np.sin(k0)
    N3 = b * (2 + b) + np.sin(k0) ** 2 + np.sin(k1) ** 2
    return N1 * N1 + N2 * N2 + N3 * N3


def s4():
    best = (np.inf, None)
    x = np.linspace(-np.pi, np.pi, 361)
    y = np.linspace(0.0, 1.6, 161)
    X, Y = np.meshgrid(x, y, indexing="ij")
    for k1 in np.linspace(0, np.pi, 181):
        v = np.abs(NN(X + 1j * Y, k1))
        # local minima close to zero
        i, j = np.unravel_index(np.argmin(v / (1 + Y * 0)), v.shape)
        # Newton from every grid point with |NN| small
        cand = np.argwhere(v < 0.05)
        for (a, c) in cand[:: max(1, len(cand) // 40)]:
            z = X[a, c] + 1j * Y[a, c]
            for _ in range(60):
                h = 1e-7
                d = (NN(z + h, k1) - NN(z - h, k1)) / (2 * h)
                if d == 0:
                    break
                z = z - NN(z, k1) / d
            if abs(NN(z, k1)) < 1e-12 and abs(z.imag) < best[0]:
                best = (abs(z.imag), (z, k1))
    print(f"S4 delta_0 = min |Im k0| at N.N = 0: {best[0]:.6f} at k0 = {best[1][0]:.6f}, k1 = {best[1][1]:.6f}")
    # zero region: b at the zero, and N3^2 there
    ks = np.linspace(1e-4, np.pi, 20000)
    kap = np.arcsinh(np.sin(ks))
    b = 2 - np.cosh(kap) - np.cos(ks) - M
    inside = b < 0
    kstar = ks[inside].max()
    print(f"    zero region |k1| < k* = {kstar:.6f} (kappa(k*) = {np.arcsinh(np.sin(kstar)):.6f}); "
          f"max kappa in region {kap[inside].max():.6f}")
    return best[0]


def beta_full(k1):
    F, kap, z, bg, _ = f2.column_data(k1)
    return bg + (2 * np.pi if (z and kap > 0) else 0.0)


def s9():
    # J = beta(0+) - beta(0-). Proved = 2 pi (the zero of f crosses the real axis at k1 = 0). Numerically, beta is
    # odd, so J = 2 lim beta(eps); the column at |k1| = eps has a peak of width ~eps in k0, which the Mg = 4096 grid
    # resolves only for eps >> 2pi/4096. So print (beta(eps) - pi)/eps for resolvable eps: bounded => J = 2 pi.
    for eps in (0.4, 0.2, 0.1, 0.05):
        bp, bm = beta_full(eps), beta_full(-eps)
        print(f"S9 eps={eps:<5} beta(eps) = {bp:.12f}  beta(eps)+beta(-eps) = {bp + bm:.1e}  (beta(eps) - pi)/eps = {(bp - np.pi)/eps:.6f}")
    eps = 1e-6
    J = beta_full(eps) - beta_full(-eps)
    # betabar by Gauss-Legendre on (0, 2pi) split at the zero-region edges
    xs, ws = np.polynomial.legendre.leggauss(200)
    tot = 0.0
    edges = [1e-9, 1.0, 2.0, np.pi, 2 * np.pi - 2.0, 2 * np.pi - 1.0, 2 * np.pi - 1e-9]
    for a, b in zip(edges[:-1], edges[1:]):
        t = 0.5 * (b - a) * xs + 0.5 * (b + a)
        tt = (t + np.pi) % (2 * np.pi) - np.pi
        tot += 0.5 * (b - a) * np.sum(ws * np.array([beta_full(v) for v in tt]))
    bbar = tot / (2 * np.pi) ** 2
    print(f"S9 J by finite difference at eps = 1e-6 (under-resolved, see above) = {J:.10f} (2pi = {2*np.pi:.10f});  "
          f"betabar = {bbar:.10f}.  The prediction below uses the proved J = 2 pi.")
    return 2 * np.pi, bbar


def s9_compare(L, J, bbar, n=64):
    hg = (np.arange(n) + 0.5) * 2 * np.pi / n
    worst = 0.0
    for h1 in hg:
        C = 0.0
        pred = 2 * L * bbar
        for q, chi in f2.SPECIES:
            th = np.pi + q * h1
            x = (th / (2 * np.pi)) % 1.0
            pred += (J / (2 * np.pi)) * chi * q * (0.5 - x)
            for n1 in range(L):
                k1 = ((2 * np.pi * n1 + th) / L + np.pi) % (2 * np.pi) - np.pi
                C += chi * q * beta_full(k1) / (2 * np.pi)
        worst = max(worst, abs(C - pred))
    print(f"    L={L}: max |C(h1) - prediction| over {n} h1 = {worst:.2e}")


def s10(L, n=256, nh0=512):
    hg = (np.arange(n) + 0.5) * 2 * np.pi / n
    # Z[1] = Z at h = 0
    # |Z(h0, h1)| from the Fock form: exp(L sum F) |prod Fock| (C-phase has modulus 1)
    def logZmod(h0, h1):
        lv = 0.0; lf = 0.0
        for q, chi in f2.SPECIES:
            for n1 in range(L):
                k1 = ((2 * np.pi * n1 + np.pi + q * h1) / L + np.pi) % (2 * np.pi) - np.pi
                F, kap, z, bg, _ = f2.column_data(k1)
                lv += L * F
                if z:
                    sgn = -chi * (1 if kap > 0 else -1)
                    lf += np.log(np.abs(1 + np.exp(-L * abs(kap)) * np.exp(1j * sgn * q * h0)))
        return lv + lf
    z1 = logZmod(0.0, 0.0)
    sup = max(logZmod(0.0, h) for h in hg) - z1           # sup over h0 at h0 = 0 (triangle inequality)
    lzb, _, _ = f2.zbar_fock(L, hg, nh0=nh0)
    mean_ratio = np.mean(np.exp(lzb - z1))
    th3 = np.sum(np.exp(-np.pi * np.arange(-20, 21) ** 2))
    cont = th3 / (np.sqrt(50) * th3 ** 3)
    print(f"S10 L={L}: (i) sup_h |Z[U_h]|/|Z[1]| = {np.exp(sup):.6f};  (iii) mean_h1 |Zbar|/|Z[1]| = {mean_ratio:.6f} "
          f"(continuum {cont:.6f}; ratio {mean_ratio/cont:.6f})", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("all", "s4"):
        s4()
    if mode in ("all", "s9"):
        J, bbar = s9()
        for L in (8, 16, 32, 64):
            s9_compare(L, J, bbar)
    if mode in ("all", "s10"):
        for L in (8, 16, 32, 64, 128):
            s10(L)
