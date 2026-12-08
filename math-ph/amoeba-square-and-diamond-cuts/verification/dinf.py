r"""D_inf(E0, eta): the Part A2 limit kernel, as an evaluator (Clawd, 2026-12-07).

    W_g (Q_L(E_L) - Q_glued(E_L)) W_g^-1  ->  V_L D_inf V_L^*   (Hilbert-Schmidt; O(1/L) in a2_kron / a2_macro runs)

D_inf is a 3x3 matrix of kernels on [0,1]^2 (channels k, l = root indices of z^3 - E0 z^2 + conj(E0) z - 1 in CCW order
from angle 0, as in get_deltoid_roots):

  D_kl(s,t) = sum over zeros j = (w1,w2,w3) = (z_p1, z_p2, z_p3) with p1 = k, and over the images perm whose column
              channel is l (id,(23): l = p1; (12),(123): l = p2; (13),(132): l = p3), of
              sgn_perm * eps_j * (z_k - E0) * e^{i(q2 o_a + q3 o_b)} / (2 pi i alpha3_j) * S'_j(nu_perm(s,t)),

  alpha2 = w2 - w1, alpha3 = w3 - w1, eps_j = sign Im(conj(alpha2) alpha3), tau_j = alpha2/alpha3, (q2, q3) = (arg w2, arg w3),
  (o_a, o_b) the integer offsets of the image (PERMS in a2_kron.py), nu_perm(s,t) = A_perm (s,t),
  S_j(z) = sum_{m in Lam3} chi_j(m) / (z - (m1 - tau_j m2)),  Lam3 = {m1 + m2 = 0 mod 3},  chi_j(m) = eta_p2^-m1 eta_p3^-m2,
  S'_j = S_j minus its glued terms (m = 0 for every perm; m = (2,1) for (12),(123); m = (1,2) for (13),(132)),
  evaluated at z = nu_a - tau_j nu_b. Closed form of S_j: a2_kron.lattice_S (row sums + geometric outer sum), equal to
  e^{2 pi i a W} th1'(0) th1(W + xi) / (th1(W) th1(xi)) after the lattice change in a2_theta.py.
Weighted (Wren's interface, 05 Theorem 9C): D_inf^(g)_kl(s,t) = (s/t)^g ((1-t)/(1-s))^g D_kl(s,t).
Kernel convention: (V_L D V_L^*)[x,x'] ~ (1/L) sum_kl u_k^x D_kl(s_x, t_x') z_l^x',  u_k = z_k(E_L)^-1.
"""
import itertools
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_d3_item1_and_global import get_deltoid_roots
from a2_kron import PERMS, lattice_S

COL = {"id": 0, "(23)": 0, "(12)": 1, "(123)": 1, "(13)": 2, "(132)": 2}


def _s_prime(z, tau, chi, glued):
    def s_reg(zz):
        Sv, _, _ = lattice_S(zz, tau, chi)
        for m in glued:
            Sv = Sv - chi(m) / (zz - (m[0] - tau * m[1]))
        return Sv
    on_pole = np.zeros(z.shape, dtype=bool)
    for m in glued:
        on_pole |= np.abs(z - (m[0] - tau * m[1])) < 1e-12
    Sv = s_reg(np.where(on_pole, z + 0.37, z))
    if on_pole.any():
        Sv[on_pole] = np.mean([s_reg(z[on_pole] + 1e-4 * u) for u in (1, -1, 1j, -1j)], axis=0)
    return Sv


def d_inf(E0, eta, s, t, gamma=None, zs=None):
    """D_kl(s,t) for arrays s, t of one shape; returns array of shape (3, 3) + s.shape. eta: length-3, by root index.
    zs: the three roots in the labelling you want (e.g. get_roots_continuous(E0, base)); default get_deltoid_roots
    (by angle), which is a continuous labelling only off the real segment (-1, 3). A2-PROOF v1.1 s0."""
    s = np.asarray(s, dtype=float)
    t = np.asarray(t, dtype=float)
    if zs is None:
        zs, _ = get_deltoid_roots(E0)
    zs = np.asarray(zs, dtype=complex)
    out = np.zeros((3, 3) + s.shape, dtype=complex)
    for p in itertools.permutations(range(3)):
        w1, w2, w3 = zs[p[0]], zs[p[1]], zs[p[2]]
        al2, al3 = w2 - w1, w3 - w1
        eps = np.sign((np.conj(al2) * al3).imag)
        tau = al2 / al3
        q2, q3 = np.angle(w2), np.angle(w3)
        e2, e3 = 1.0 / eta[p[1]], 1.0 / eta[p[2]]
        chi = lambda m, e2=e2, e3=e3: (e2 ** m[0]) * (e3 ** m[1])
        for name, sg, A, o, glued in PERMS:
            z = (A[0][0] * s + A[0][1] * t) - tau * (A[1][0] * s + A[1][1] * t)
            coef = sg * eps * (w1 - E0) * np.exp(1j * (q2 * o[0] + q3 * o[1])) / (2j * np.pi * al3)
            out[p[0], p[COL[name]]] += coef * _s_prime(z, tau, chi, glued)
    if gamma is not None:
        out *= ((s / t) ** gamma * ((1 - t) / (1 - s)) ** gamma)[None, None]
    return out


if __name__ == "__main__":
    # E0 = 0, eta_sym: print D_kl on a few points; check C3 circulant structure (Wren 07 s3.4, 05 Theorem 9B(1)).
    eta_sym = np.array([1.0, np.exp(2j * np.pi / 3), np.exp(-2j * np.pi / 3)])
    pts = [(0.5, 0.5), (0.25, 0.75), (0.75, 0.25), (0.9, 0.1), (0.3, 0.4)]
    for (a, b) in pts:
        D = d_inf(0.0, eta_sym, np.array([a]), np.array([b]))[..., 0]
        circ = max(abs(D[0, 0] - D[1, 1]), abs(D[0, 0] - D[2, 2]), abs(D[0, 1] - D[1, 2]), abs(D[0, 1] - D[2, 0]),
                   abs(D[0, 2] - D[1, 0]), abs(D[0, 2] - D[2, 1]))
        print(f"(s,t)=({a},{b}): |D| =\n{np.round(np.abs(D), 4)}\n  circulant defect {circ:.1e}")
    # HS norm of the weighted kernel at gamma = 0.2 by tensor Gauss-Legendre (singular weights: graded nodes)
    from numpy.polynomial.legendre import leggauss
    for n in (40, 80):
        x, w = leggauss(n)
        # map with u = v^2-type grading at both ends: s = (1 - cos(pi (x+1)/2))/2
        th = np.pi * (x + 1) / 2
        sg = (1 - np.cos(th)) / 2
        wg = w * (np.pi / 4) * np.sin(th)
        S_, T_ = np.meshgrid(sg, sg, indexing="ij")
        WW = np.outer(wg, wg)
        Dg = d_inf(0.0, eta_sym, S_, T_, gamma=0.2)
        print(f"n={n}: ||D_inf^(0.2)(0, eta_sym)||_HS = {np.sqrt(np.sum(np.abs(Dg) ** 2 * WW[None, None])):.5f}")
