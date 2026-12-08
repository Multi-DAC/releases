r"""A2 step 1 (Clawd, 2026-12-07): far-field of the plane Green function G_inf(a, b; E) for E in int(D).

G_inf(a,b) = (2pi)^-2 int int e^{i(q2 a + q3 b)} / sigma(q) d^2q,  sigma = e^{-i(q2+q3)} + e^{i q2} + e^{i q3} - E,
computed exactly by Wren's Lemma 7.0 1D quadrature (eval_G_inf_1d_quad). Claim to test:

  G_inf(n) = sum over the 6 zeros q* (e^{-i(q2+q3)}, e^{iq2}, e^{iq3}) = a permutation (w1, w2, w3) of the roots,
             e^{i q*.n} / (2 pi |det A| kappa(n))  + O(|n|^-2),

where sigma ~ i(alpha2 xi2 + alpha3 xi3), alpha2 = w2 - w1, alpha3 = w3 - w1, det A = Im(conj(alpha2) alpha3), and
kappa(n) in C solves Re(conj(kappa) alpha2) = n2, Re(conj(kappa) alpha3) = n3.
A control that can fail: the same formula with conj(kappa) in place of kappa, and with one zero dropped.
"""
import itertools
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_d3_item1_and_global import eval_G_inf_1d_quad, get_deltoid_roots


def g_exact(quad, a, b):
    v, r1, r2, bw = quad
    rho = r1 ** b if b >= 0 else r2 ** b
    return complex(np.sum((v ** a) * rho * bw))


def zeros(E):
    zs, _ = get_deltoid_roots(E)
    out = []
    for p in itertools.permutations(range(3)):
        w1, w2, w3 = zs[p[0]], zs[p[1]], zs[p[2]]
        a2, a3 = w2 - w1, w3 - w1
        detA = (np.conj(a2) * a3).imag
        M = np.array([[a2.real, a2.imag], [a3.real, a3.imag]])
        out.append(dict(w=(w1, w2, w3), q2=np.angle(w2), q3=np.angle(w3), M=M, detA=detA))
    return out


def g_far(zl, a, b, variant="main", drop=None):
    tot = 0j
    for i, z in enumerate(zl):
        if drop is not None and i == drop:
            continue
        kr, ki = np.linalg.solve(z["M"], np.array([a, b], dtype=float))
        kap = kr + 1j * ki
        if variant == "conj":
            kap = np.conj(kap)
        tot += np.exp(1j * (z["q2"] * a + z["q3"] * b)) / (2 * np.pi * abs(z["detA"]) * kap)
    return tot


def main():
    for E in [0.0 + 0.0j, 0.5 + 0.3j, -0.688 + 0.632j, 1.7 + 0.2j]:
        quad = eval_G_inf_1d_quad(E, n_gl=200, max_panel=0.05)
        zl = zeros(E)
        print(f"\nE = {E}")
        for R in [20, 40, 80, 160]:
            errs, errs_c, errs_d, mags = [], [], [], []
            for ang in np.linspace(0.1, 2 * np.pi, 13)[:-1]:
                a, b = int(round(R * np.cos(ang))), int(round(R * np.sin(ang)))
                ge = g_exact(quad, a, b)
                mags.append(abs(ge))
                errs.append(abs(ge - g_far(zl, a, b)))
                errs_c.append(abs(ge - g_far(zl, a, b, "conj")))
                errs_d.append(abs(ge - g_far(zl, a, b, drop=0)))
            print(f"  R={R:3d}: |G| median {np.median(mags):.2e}; max err main {max(errs):.2e} "
                  f"(R^2*err {R*R*max(errs):.3f}); conj-control {max(errs_c):.2e}; drop-one-zero control {max(errs_d):.2e}")


if __name__ == "__main__":
    main()
