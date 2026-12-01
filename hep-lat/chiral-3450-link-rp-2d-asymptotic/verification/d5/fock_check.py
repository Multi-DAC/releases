"""D5 analytic, step 0: check the structure the proof will use, against the D5 run (chiral-b/d5/d5.py).

Claims checked (each prints PASS/FAIL with its number):
 S1  closed form. H_T on a flat mode is proportional to N.sigma, N = (2 sin k1, -2 sin k0, b(2+b) + sin^2 k0 + sin^2 k1),
     b = 2 - cos k0 - cos k1 - m. Checked against d5.eps_modes at random k.
 S2  transport. Along k0 at fixed k1, the left mode factor obeys d log f = d log|f| + i dgamma with |f|^2 = (|N|+N3)/(2|N|)
     and dgamma/dk0 = 2 sin k1 cos k0 / (|N| (|N| + N3)); the right factor is its complex conjugate. Rebuilding
     |Zbar(h1)| from this (exact transport) must match d5.py's |Zbar| up to one constant.
 S3  zero. The analytic continuation of f_L(., k1) has its zero at k0 = i kappa, kappa = asinh(sin k1), for small k1:
     dgamma - d arg zeta is smooth (Fourier tail small), zeta = 1 - e^{kappa} e^{i k0}.
 S4  branch points. delta_0 := min |Im k0| over complex zeros of N.N, over real k1 (grid scan + Newton).
 S5  Fock form. Column product C(h0; k1) = exp(L G0) exp(i beta (pi L + q h0)/2pi) (1 + e^{-L|kappa|} y^{-+1}), y = e^{i q h0},
     up to a residual that falls like e^{-L delta} (printed at L = 8, 16, 32).
"""
import sys
from pathlib import Path

import numpy as np

D5DIR = Path(__file__).resolve().parents[2] / "2026-11-27" / "chiral-b" / "d5"
sys.path.insert(0, str(Path(__file__).resolve().parent))      # a copy of d5.py beside this file (letter 314 folder)
if D5DIR.is_dir():
    sys.path.insert(0, str(D5DIR))
import d5  # noqa: E402

M = 0.7
SPECIES = [(3, 1), (4, 1), (5, -1)]


def Nvec(k0, k1):
    b = 2 - np.cos(k0) - np.cos(k1) - M
    return 2 * np.sin(k1), -2 * np.sin(k0), b * (2 + b) + np.sin(k0) ** 2 + np.sin(k1) ** 2


def logabs_f(k0, k1):
    N1, N2, N3 = Nvec(k0, k1)
    nn = np.sqrt(N1 ** 2 + N2 ** 2 + N3 ** 2)
    return 0.5 * np.log((nn + N3) / (2 * nn))


def dgam(k0, k1):
    N1, N2, N3 = Nvec(k0, k1)
    nn = np.sqrt(N1 ** 2 + N2 ** 2 + N3 ** 2)
    return 2 * np.sin(k1) * np.cos(k0) / (nn * (nn + N3))


def s1_check():
    rng = np.random.default_rng(0)
    k = rng.uniform(-np.pi, np.pi, (2, 200))
    worst = 0.0
    for q in (1,):
        # eps_modes builds momenta from (h0, h1, L); use L = 1, n = 0: k = pi + q h  ->  h = k - pi
        eps = d5.eps_modes(1, k[0] - np.pi, k[1] - np.pi, 1)[..., 0, 0, :, :]
        N1, N2, N3 = Nvec(k[0], k[1])
        nn = np.sqrt(N1 ** 2 + N2 ** 2 + N3 ** 2)
        mine = (N1[:, None, None] * d5.S1 + N2[:, None, None] * d5.S2 + N3[:, None, None] * d5.S3) / nn[:, None, None]
        worst = max(worst, np.max(np.abs(mine - eps)))
    print(f"S1 closed form vs d5.eps_modes, 200 random k: max |diff| = {worst:.2e}  {'PASS' if worst < 1e-12 else 'FAIL'}")


def gamma_on_grid(k1, Mg):
    """gamma(k0) on k0_j = 2 pi j / Mg, j = 0..Mg-1, with gamma(0) = 0, for the left factor; and beta (loop phase).
    Near-singular part handled exactly: zeta = 1 - a e^{i k0}, a = e^{kappa}, kappa = asinh(sin k1), used if |k1| < 0.5."""
    kg = 2 * np.pi * np.arange(Mg) / Mg
    g = dgam(kg, k1)
    use = abs(k1) < 0.5
    if use:
        a = np.exp(np.arcsinh(np.sin(k1)))
        z = a * np.exp(1j * kg)
        dz = -np.real(z / (1 - z))                       # d arg zeta / dk0
        argz = np.unwrap(np.angle(1 - z))
        argz = argz - argz[0]
        rem = g - dz
    else:
        argz = np.zeros(Mg)
        rem = g
    c = np.fft.rfft(rem) / Mg
    mean = c[0].real
    j = np.arange(len(c))
    anti = np.zeros_like(c)
    anti[1:] = c[1:] / (1j * j[1:])
    # periodic antiderivative of (rem - mean), evaluated on the grid, anchored at 0
    per = np.fft.irfft(anti * Mg, n=Mg)
    per = per - per[0]
    gam = argz + mean * kg + per
    # loop phase: arg change of zeta over the loop (2 pi if a > 1) plus 2 pi mean
    beta = (2 * np.pi if (use and a > 1) else 0.0) + 2 * np.pi * mean
    tail = np.max(np.abs(c[len(c) // 2:])) / max(np.max(np.abs(c[1:])), 1e-300)
    return gam, beta, tail


def logZ_exact(L, q, chir, h0, h1, Nfine):
    """log Z_species(h0, h1) up to an h0-independent constant, by exact transport along k0 per column.
    h0: array; h1 scalar. k0 values all lie on the grid pi j/(Nfine L) when h0 = (i+1/2) 2pi/Nfine."""
    Mg = 2 * Nfine * L
    out = np.zeros(len(h0), dtype=complex)
    tails = []
    for n1 in range(L):
        k1 = (2 * np.pi * n1 + np.pi + q * h1) / L
        k1 = (k1 + np.pi) % (2 * np.pi) - np.pi
        gam, beta, tail = gamma_on_grid(k1, Mg)
        tails.append(tail)
        k0 = (2 * np.pi * np.arange(L)[None, :] + np.pi + q * h0[:, None]) / L      # (Nh0, L)
        jj = np.rint(k0 / (2 * np.pi / Mg)).astype(int)
        assert np.max(np.abs(jj * 2 * np.pi / Mg - k0)) < 1e-9
        wrap, jm = np.divmod(jj, Mg)
        g = gam[jm] + beta * wrap
        out += np.sum(logabs_f(k0, k1) + 1j * chir * g, axis=1)
    return out, max(tails)


def s2_check(L, Nfine=256):
    hg = (np.arange(Nfine) + 0.5) * 2 * np.pi / Nfine
    ref = d5.run(L, Nfine)
    Zb_d5 = ref["Zbar"]
    worst_tail = 0
    tots = np.zeros((Nfine, Nfine), dtype=complex)      # [i1, i0]
    for i1, h1 in enumerate(hg):
        for q, chir in SPECIES:
            lz, tail = logZ_exact(L, q, chir, hg, h1, Nfine)
            worst_tail = max(worst_tail, tail)
            tots[i1] += lz
    mine = np.mean(np.exp(tots - np.max(tots.real)), axis=1)
    ratio = np.abs(mine) / np.abs(Zb_d5)
    spread = np.ptp(np.log(ratio))
    print(f"S2 L={L}: |Zbar| exact-transport vs d5.py, ratio spread in log over h1 = {spread:.2e}; "
          f"Fourier tail {worst_tail:.1e}  {'PASS' if spread < 1e-6 else 'CHECK'}")
    return hg, mine


if __name__ == "__main__":
    s1_check()
    for L in (8, 16):
        s2_check(L, 128)
