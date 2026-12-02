"""P2 control (SEAL-third-ray-and-wilson.md): the same transverse polarisation function for plain massless Wilson
fermions (r = 1). Conventions are Wren's (her Dw at m = 0 is this operator; vertex = her dw1_pk; tadpole = her V2).
Clawd, 2026-12-02.

Controls, in order (each must pass before the next step is believed):
 C1. Brute force: D_W[A] built in position space on an L x L antiperiodic lattice, with A_mu(x) = c a_mu e^{ikx} + cc.
     The c cbar coefficient of ln det (exact second-order formula, dense matrices) must equal sum_P q_W(P; k) on the
     AP momentum grid, to 1e-11, for the transverse and the pure-gauge polarisation.
 C2. Gauge invariance: for the pure-gauge polarisation (e^{ik_mu} - 1), sum_P q = 0 at finite L (to 1e-11) and the
     continuous integral is 0 (to quadrature accuracy).
 C3. Pi_T^W(k) -> 1/pi.
Then R_W(k) = (1 - pi Pi_T^W)/lambda on the x ray, j = 6..12.
Usage: python pit_wilson.py [n] [sigma]
"""
import sys, math, time, itertools
import numpy as np
import pit_kernel as pk
from pit_R_of_k import axis_nodes

G = [pk.G0, pk.G1]


def dinv(P0, P1, r=1.0):
    c0, c1, s0, s1 = np.cos(P0), np.cos(P1), np.sin(P0), np.sin(P1)
    b = r * (2.0 - c0 - c1)
    den = b ** 2 + s0 ** 2 + s1 ** 2
    z = np.zeros_like(b)
    return pk.mat2(b / den, -1j * s0 / den, -1j * s1 / den, z)


def q_wilson(P0, P1, k0, k1, a0, a1, r=1.0):
    """Per-momentum Re(tad + bub), polarisation (a0, a1) as given."""
    S = dict(P0=P0, P1=P1)
    Sp = dict(P0=P0 + k0, P1=P1 + k1)
    V_pk = pk.dw1_pk(S, Sp, a0, a1)                    # block (P+k <- P), coefficient of c
    if r != 1.0:
        raise NotImplementedError("dw1_pk is r = 1")
    V_mk = pk.g5conj(V_pk)                             # block (P <- P+k), coefficient of cbar
    c0, c1, s0, s1 = np.cos(P0), np.cos(P1), np.sin(P0), np.sin(P1)
    z = np.zeros_like(c0)
    V2 = (abs(a0) ** 2) * pk.mat2(c0, -1j * s0, z, z) + (abs(a1) ** 2) * pk.mat2(c1, z, -1j * s1, z)
    Di, Dik = dinv(P0, P1, r), dinv(P0 + k0, P1 + k1, r)
    X = pk.mm(Di, V2)
    Y = pk.mm(pk.mm(Di, V_mk), pk.mm(Dik, V_pk))
    return (X[..., 0, 0] + X[..., 1, 1] - (Y[..., 0, 0] + Y[..., 1, 1])).real


def brute_ccb(L, kn, a, r=1.0):
    """Exact c cbar coefficient of ln det D_W[A] in position space, antiperiodic in both directions."""
    N = 2 * L * L
    idx = lambda x0, x1: 2 * ((x0 % L) * L + (x1 % L))
    k = 2 * math.pi * np.array(kn) / L
    D0 = np.zeros((N, N), complex); Dc = np.zeros((N, N), complex)
    Dcb = np.zeros((N, N), complex); Dccb = np.zeros((N, N), complex)
    I2 = np.eye(2)
    for x0, x1 in itertools.product(range(L), range(L)):
        i = idx(x0, x1)
        D0[i:i + 2, i:i + 2] += 2 * r * I2
        for mu in (0, 1):
            e = [0, 0]; e[mu] = 1
            x = np.array([x0, x1])
            # forward hop: -(1/2)(r - g_mu) U_mu(x) psi(x+mu)
            y = x + e
            sgn = -1.0 if y[mu] == L else 1.0
            j = idx(*y)
            M = -0.5 * (r * I2 - G[mu]) * sgn
            ph = np.exp(1j * k @ x)
            D0[i:i + 2, j:j + 2] += M
            Dc[i:i + 2, j:j + 2] += M * (1j * a[mu] * ph)
            Dcb[i:i + 2, j:j + 2] += M * (1j * np.conj(a[mu]) / ph)
            Dccb[i:i + 2, j:j + 2] += M * (-abs(a[mu]) ** 2)
            # backward hop: -(1/2)(r + g_mu) conj(U_mu(x-mu)) psi(x-mu)
            y = x - e
            sgn = -1.0 if y[mu] == -1 else 1.0
            j = idx(*y)
            M = -0.5 * (r * I2 + G[mu]) * sgn
            ph = np.exp(1j * k @ y)
            D0[i:i + 2, j:j + 2] += M
            Dc[i:i + 2, j:j + 2] += M * (-1j * a[mu] * ph)
            Dcb[i:i + 2, j:j + 2] += M * (-1j * np.conj(a[mu]) / ph)
            Dccb[i:i + 2, j:j + 2] += M * (-abs(a[mu]) ** 2)
    Di = np.linalg.inv(D0)
    return (np.trace(Di @ Dccb) - np.trace(Di @ Dcb @ Di @ Dc)).real


def pols(k0, k1):
    a0, a1, lam = pk.pol(k0, k1)
    return (a0, a1), (np.exp(1j * k0) - 1.0, np.exp(1j * k1) - 1.0), lam


def integral(k0, k1, a0, a1, n, sigma, chunk=48):
    n0, w0 = axis_nodes([0.0, -k0], n, sigma)
    n1, w1 = axis_nodes([0.0, -k1], n, sigma)
    tot = comp = 0.0
    for i in range(0, n0.size, chunk):
        P0, P1 = np.meshgrid(n0[i:i + chunk], n1, indexing="ij")
        part = float(np.sum(w0[i:i + chunk, None] * w1[None, :] * q_wilson(P0, P1, k0, k1, a0, a1)))
        y = part - comp; t = tot + y; comp = (t - tot) - y; tot = t
    return tot / (4 * math.pi ** 2)


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    sigma = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1
    worst = 0.0; worst_gauge = 0.0
    for L in (6, 8):
        p = 2 * math.pi * (np.arange(L) + 0.5) / L
        P0, P1 = np.meshgrid(p, p, indexing="ij")
        for kn in ((1, 0), (1, 1), (2, 1), (0, 3)):
            k0, k1 = 2 * math.pi * kn[0] / L, 2 * math.pi * kn[1] / L
            aT, aG, lam = pols(k0, k1)
            for name, a in (("T", aT), ("G", aG)):
                mom = float(q_wilson(P0, P1, k0, k1, a[0], a[1]).sum())
                bru = brute_ccb(L, kn, a)
                worst = max(worst, abs(mom - bru))
                if name == "G":
                    worst_gauge = max(worst_gauge, abs(mom))
    print(f"C1 brute vs momentum: worst |diff| = {worst:.2e}  {'PASS' if worst < 1e-11 else 'FAIL'}")
    print(f"C2a finite-L pure-gauge coefficient: worst |sum q| = {worst_gauge:.2e}  {'PASS' if worst_gauge < 1e-11 else 'FAIL'}")
    sys.stdout.flush()
    for kk in (0.3, 0.05):
        aT, aG, lam = pols(kk, 0.0)
        g = integral(kk, 0.0, aG[0], aG[1], n, sigma)
        print(f"C2b infinite-volume pure-gauge integral at |k| = {kk}: {g:.3e}")
    print(f"ray=x n={n} sigma={sigma}  (C3: Pi_T column should tend to 1/pi = {1 / math.pi:.15f})")
    prev = None
    for j in range(6, 13):
        t = time.time()
        kk = 2.0 ** (-j)
        aT, aG, lam = pols(kk, 0.0)
        I = integral(kk, 0.0, aT[0], aT[1], n, sigma)
        R = (1.0 + math.pi * I) / lam
        step = "" if prev is None else f"  step {R - prev:+.6e}"
        print(f"j={j:2d} |k|={kk:.3e}  Pi_T={-I:.15f}  R_W={R:.9f}{step}  ({time.time() - t:.1f}s)")
        sys.stdout.flush()
        prev = R
