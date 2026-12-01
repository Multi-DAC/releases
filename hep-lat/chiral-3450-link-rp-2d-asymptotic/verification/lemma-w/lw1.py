"""Lemma W in 2D, checks T0-T5. Run: OPENBLAS_NUM_THREADS=1 python -B lw1.py [T0 T1 ...] > out-lw1.log

T0 (trivial).  The transport measure's closure along h_0: eps(h_1) := C_exact(h_1) - round(C_exact(h_1)), where
               C_exact = sum_s chi q sum_{n1} beta(k1)/2pi (Lemma Q). Any single-valued measure must undo the phase
               e^{2 pi i eps} around the h_0 loop, so 2 pi |eps| is the smallest correction possible there.
               Also measured directly from d5.py's discrete transport (close0) at small L.
T1.  The band curvature Omega(k) := i tr P[d0 P, d1 P] for P = (1 + n.sigma)/2 (left; right is -Omega), closed form
     -(1/2) n.(d0 n x d1 n), against finite differences of d5.eps_modes; and int Omega d^2k / 2pi (= -deg).
T2.  Fourier coefficients c_m := (2pi)^-2 int Omega e^{-i m.k} d^2k by FFT; symmetry c_(m,0) = c_(0,m); decay rate.
T3.  The total flat-torus curvature C(h) := sum_s chi_s (q_s/L)^2 sum_modes Omega(k_n(h)) by the direct mode sum,
     against its Poisson series sum_s chi q^2 sum_{l != 0} c_{Ll} (-1)^{l0+l1} e^{i q l.h}, and the bound
     sup|C| <= 50 S_L, S_L := sum_{l != 0} |c_{Ll}|.
T4.  KK's W_0 transcribed to 2D, W_0(h_1) = -(1/2pi) int_0^{h_1} dr_1 oint dr_0 C(r_0, r_1), against eps(h_1).
T5.  W_1, the O(2,Z) average Wbar, dWbar = C, periodicity, sup norms; and the corrected d5 transport
     Z^tr exp(-i int Wbar.dh) closes along h_0.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
D5A = HERE.parent / "d5"  # release copy: was "d5a"
D5DIR = HERE.parents[1] / "2026-11-27" / "chiral-b" / "d5"
sys.path.insert(0, str(D5DIR))
sys.path.insert(0, str(D5A))
sys.path.insert(0, str(HERE))  # copies of d5.py, fock2.py, fock_check.py beside this file (as sent to Wren) win
import d5  # noqa: E402
import fock2 as f2  # noqa: E402

M = 0.7
SPECIES = [(3, 1), (4, 1), (5, -1)]


def Nfull(k0, k1):
    k0, k1 = np.broadcast_arrays(k0, k1)
    s0, s1, c0, c1 = np.sin(k0), np.sin(k1), np.cos(k0), np.cos(k1)
    b = 2 - c0 - c1 - M
    N = np.array([2 * s1, -2 * s0, b * (2 + b) + s0 ** 2 + s1 ** 2])
    d0 = np.array([0 * k0, -2 * c0, (2 + 2 * b) * s0 + 2 * s0 * c0])
    d1 = np.array([2 * c1, 0 * k1, (2 + 2 * b) * s1 + 2 * s1 * c1])
    return N, d0, d1


def Omega(k0, k1):
    """i tr P[d0 P, d1 P] for P = (1 + n.sigma)/2 = -(1/2) N.(d0N x d1N)/|N|^3 (complex k allowed, principal branch)."""
    N, d0, d1 = Nfull(k0, k1)
    trip = np.einsum("i...,i...->...", N, np.cross(d0, d1, axis=0))
    nn = np.einsum("i...,i...->...", N, N)
    return -0.5 * trip / nn ** 1.5


def eps_T0(L, h1s, Mg=4096):
    out = []
    for h1 in h1s:
        C = 0.0
        for q, chi in SPECIES:
            th = np.pi + q * h1
            for n1 in range(L):
                k1 = ((2 * np.pi * n1 + th) / L + np.pi) % (2 * np.pi) - np.pi
                F, kap, z, bg, _ = f2.column_data(k1, Mg)
                beta = bg + (2 * np.pi if (z and kap > 0) else 0.0)
                C += chi * q * beta / (2 * np.pi)
        out.append(C - np.round(C))
    return np.array(out)


def d5_transport_logZ(L, N):
    """d5.run's transport, returning logZ[i0, i1] and close0[i1] (complex)."""
    hgrid = (np.arange(N) + 0.5) * 2 * np.pi / N
    logZ = np.zeros((N, N), dtype=complex)
    close0 = np.zeros(N, dtype=complex)
    for q, chir in SPECIES:
        P = d5.proj(d5.eps_modes(q, hgrid[0], hgrid[0], L), chir)
        u = d5.start_vec(P, chir)
        col = np.zeros((N, L, L, 2), dtype=complex)
        col[0] = u
        for j in range(1, N):
            u = d5.transport(u, d5.proj(d5.eps_modes(q, hgrid[0], hgrid[j], L), chir))
            col[j] = u
        U = col.copy()
        logZ[0] += d5.log_factor(U, chir)
        for i in range(1, N):
            U = d5.transport(U, d5.proj(d5.eps_modes(q, np.full(N, hgrid[i]), hgrid, L), chir))
            logZ[i] += d5.log_factor(U, chir)
        U = d5.transport(U, d5.proj(d5.eps_modes(q, np.full(N, hgrid[0] + 2 * np.pi), hgrid, L), chir))
        close0 += d5.log_factor(U, chir) - d5.log_factor(col, chir)
    return hgrid, logZ, close0


def wrap(x):
    return (x + np.pi) % (2 * np.pi) - np.pi


# ---------------------------------------------------------------- T1
def T1():
    rng = np.random.default_rng(1)
    k = rng.uniform(-np.pi, np.pi, (2, 300))
    h = 1e-5
    worst = 0.0
    for j in range(k.shape[1]):
        k0, k1 = k[:, j]

        def P(a, b):
            e = d5.eps_modes(1, a - np.pi, b - np.pi, 1)[0, 0]
            return 0.5 * (np.eye(2) + e)
        P0 = P(k0, k1)
        dP0 = (P(k0 + h, k1) - P(k0 - h, k1)) / (2 * h)
        dP1 = (P(k0, k1 + h) - P(k0, k1 - h)) / (2 * h)
        fd = 1j * np.trace(P0 @ (dP0 @ dP1 - dP1 @ dP0))
        worst = max(worst, abs(fd - Omega(k0, k1)), abs(fd.imag))
    print(f"T1 Omega closed form vs i tr P[d0P,d1P] by central differences (h=1e-5), 300 random k: max |diff| = {worst:.2e}"
          f"  {'PASS' if worst < 1e-7 else 'FAIL'} (bar 1e-7, the FD error)")
    for K in (256, 1024):
        g = 2 * np.pi * np.arange(K) / K
        K0, K1 = np.meshgrid(g, g, indexing="ij")
        tot = np.mean(Omega(K0, K1)) * (2 * np.pi) ** 2
        print(f"T1 int Omega d^2k / 2pi on a {K}^2 grid = {tot / (2 * np.pi):.15f}  (so deg n = {-tot / (2*np.pi):+.0f})")
    # symmetries used: Omega(-k0,k1) = Omega(k0,k1), Omega(k1,k0) = Omega(k0,k1)
    a, b = k
    print(f"T1 symmetries: max|Om(-k0,k1)-Om| = {np.max(np.abs(Omega(-a, b) - Omega(a, b))):.1e}, "
          f"max|Om(k1,k0)-Om| = {np.max(np.abs(Omega(b, a) - Omega(a, b))):.1e}")


# ---------------------------------------------------------------- T2
_C_CACHE = {}


def coeffs(K=1024):
    if K not in _C_CACHE:
        g = 2 * np.pi * np.arange(K) / K
        K0, K1 = np.meshgrid(g, g, indexing="ij")
        c = np.fft.fft2(Omega(K0, K1)) / K ** 2      # c[m0, m1] = (2pi)^-2 int Omega e^{-i m.k}
        _C_CACHE[K] = c
    return _C_CACHE[K]


def cm(m0, m1, K=1024):
    c = coeffs(K)
    return c[m0 % K, m1 % K]


def T2():
    c = coeffs(1024)
    c2 = coeffs(512)
    print(f"T2 c_(0,0) = {c[0,0].real:.15f}  (= -deg/2pi = {1/(2*np.pi):.15f})")
    print(f"T2 max |Im c| = {np.max(np.abs(c.imag)):.1e};  max|c - c^T| = {np.max(np.abs(c - c.T)):.1e}")
    print("T2   m    c_(0,m)        c_(m,m)        c_(0,m) at K=512   ratio c_(0,m)/c_(0,m-2)")
    prev = None
    for m in range(2, 42, 2):
        v, d, v2 = cm(0, m).real, cm(m, m).real, c2[0, m].real
        r = "" if prev is None else f"{v / prev:+.4f} -> rate {-np.log(abs(v / prev)) / 2:.4f}"
        print(f"T2  {m:3d}  {v:+.6e}  {d:+.6e}  {v2:+.6e}   {r}")
        prev = v
    print(f"T2 for reference: delta_0 = 0.832909 (D5 Lemma A1, the k0-strip at real k1).")


# ---------------------------------------------------------------- T3
def C_direct(L, h0, h1):
    """sum_s chi (q/L)^2 sum_modes Omega(k_n(h)); h0, h1 broadcastable arrays."""
    h0 = np.asarray(h0, float)[..., None, None]
    h1 = np.asarray(h1, float)[..., None, None]
    n = np.arange(L)
    out = 0.0
    for q, chi in SPECIES:
        k0 = (2 * np.pi * n[:, None] + np.pi + q * h0) / L
        k1 = (2 * np.pi * n[None, :] + np.pi + q * h1) / L
        out = out + chi * (q / L) ** 2 * np.sum(Omega(k0, k1), axis=(-2, -1))
    return out


def per_species_const(L, h0, h1, q):
    h0 = np.asarray(h0, float)[..., None, None]
    h1 = np.asarray(h1, float)[..., None, None]
    n = np.arange(L)
    k0 = (2 * np.pi * n[:, None] + np.pi + q * h0) / L
    k1 = (2 * np.pi * n[None, :] + np.pi + q * h1) / L
    return np.sum(Omega(k0, k1), axis=(-2, -1)) / L ** 2


def C_series(L, h0, h1, lmax=3):
    out = 0.0
    for q, chi in SPECIES:
        for l0 in range(-lmax, lmax + 1):
            for l1 in range(-lmax, lmax + 1):
                if l0 == 0 and l1 == 0:
                    continue
                out = out + chi * q ** 2 * cm(L * l0, L * l1).real * (-1) ** (l0 + l1) * np.cos(q * (l0 * h0 + l1 * h1))
    return out


def S_L(L, lmax=6):
    return sum(abs(cm(L * a, L * b)) for a in range(-lmax, lmax + 1) for b in range(-lmax, lmax + 1) if (a, b) != (0, 0))


def T3(Ls=(8, 12, 16, 24, 32)):
    ng = 48
    hg = (np.arange(ng) + 0.5) * 2 * np.pi / ng
    H0, H1 = np.meshgrid(hg, hg, indexing="ij")
    for L in Ls:
        Cd = C_direct(L, H0, H1)
        Cs = C_series(L, H0, H1)
        per = [per_species_const(L, 0.37, 0.83, q) for q, _ in SPECIES]
        print(f"T3 L={L:2d}: sup|C| direct {np.max(np.abs(Cd)):.4e}, series {np.max(np.abs(Cs)):.4e}, "
              f"max|direct - series| {np.max(np.abs(Cd - Cs)):.1e}; bound 50 S_L = {50 * S_L(L):.4e}; "
              f"per species (1/L^2) sum Omega at h=(0.37,0.83) - 1/2pi: "
              + ", ".join(f"{p - 1/(2*np.pi):+.2e}" for p in per))


# ---------------------------------------------------------------- T4
def W0_series(L, h1, lmax=6):
    out = 0.0
    for q, chi in SPECIES:
        for l in range(1, lmax + 1):
            out = out - chi * q * 2 * cm(0, L * l).real * (-1) ** l * np.sin(q * l * h1) / l
    return out


def W0_bound(L, lmax=6):
    return sum(q for q, _ in SPECIES) * sum(2 * abs(cm(0, L * l)) / l for l in range(1, lmax + 1))


def T4(Ls=(8, 12, 16, 24, 32)):
    n = 64
    h1s = (np.arange(n) + 0.5) * 2 * np.pi / n
    for L in Ls:
        e = eps_T0(L, h1s)
        w = W0_series(L, h1s)
        print(f"T4 L={L:2d}: sup|eps| (T0, trivial) = {np.max(np.abs(e)):.4e} -> closure phase 2pi sup|eps| = "
              f"{2*np.pi*np.max(np.abs(e)):.4e};  sup|W_0| = {np.max(np.abs(w)):.4e} (bound 24 sum_l |c_(0,Ll)|/l = "
              f"{W0_bound(L):.4e});  max|eps - W_0| = {np.max(np.abs(e - w)):.2e},  max|eps + W_0| = {np.max(np.abs(e + w)):.2e}")


def T0(Ls=(8, 12)):
    for L in Ls:
        for N in (32, 64, 128):
            hg, logZ, close0 = d5_transport_logZ(L, N)
            ph = wrap(close0.imag)
            e = eps_T0(L, hg)
            print(f"T0 L={L:2d} N={N:3d}: d5 discrete transport closure phase arg(close0)/2pi: sup {np.max(np.abs(ph))/(2*np.pi):.4e};"
                  f" column eps: sup {np.max(np.abs(e)):.4e};  max|arg(close0)/2pi - eps| = {np.max(np.abs(ph/(2*np.pi) - e)):.2e};"
                  f"  max|Re close0| = {np.max(np.abs(close0.real)):.1e}")


# ---------------------------------------------------------------- T5
SYMS = [np.array(m) for m in ([[1, 0], [0, 1]], [[-1, 0], [0, 1]], [[1, 0], [0, -1]], [[-1, 0], [0, -1]],
                              [[0, 1], [1, 0]], [[0, -1], [1, 0]], [[0, 1], [-1, 0]], [[0, -1], [-1, 0]])]


def W_KK(L, h0, h1, lmax=3):
    """2D transcription of KK (time 0 = KK's 4, space 1 = KK's 1), with C := C_01:
       W_0 = -(1/2pi) int_0^{h1} dr1 oint dr0 C;  W_1 = int_0^{h0} dr0 C(r0,h1) - (h0/2pi) oint dr0 C(r0,h1)."""
    h0 = np.asarray(h0, float)
    h1 = np.asarray(h1, float)
    W0 = W0_series(L, h1) + 0 * h0
    W1 = 0.0 * h0 + 0.0 * h1
    for q, chi in SPECIES:
        for l0 in range(-lmax, lmax + 1):
            if l0 == 0:
                continue
            for l1 in range(-lmax, lmax + 1):
                c = cm(L * l0, L * l1).real * (-1) ** (l0 + l1)
                # int_0^{h0} e^{i q (l0 r + l1 h1)} dr = e^{i q l1 h1} (e^{i q l0 h0} - 1)/(i q l0)
                val = np.exp(1j * q * l1 * h1) * (np.exp(1j * q * l0 * h0) - 1) / (1j * q * l0)
                W1 = W1 + chi * q ** 2 * c * val.real
    return W0, W1


def Wbar(L, h0, h1):
    W0 = 0.0
    W1 = 0.0
    for R in SYMS:
        dR = round(np.linalg.det(R))
        a0 = R[0, 0] * h0 + R[0, 1] * h1
        a1 = R[1, 0] * h0 + R[1, 1] * h1
        V0, V1 = W_KK(L, a0 % (2 * np.pi), a1 % (2 * np.pi))
        # pullback: (R^T V)_mu = sum_nu R[nu, mu] V_nu
        W0 = W0 + dR * (R[0, 0] * V0 + R[1, 0] * V1)
        W1 = W1 + dR * (R[0, 1] * V0 + R[1, 1] * V1)
    return W0 / 8, W1 / 8


def T5(Ls=(8, 12, 16, 24, 32)):
    ng = 96
    hg = 2 * np.pi * np.arange(ng) / ng + 1e-3
    H0, H1 = np.meshgrid(hg, hg, indexing="ij")
    d = 1e-5
    for L in Ls:
        Cs = C_series(L, H0, H1)
        # C invariance under O(2,Z)
        inv = max(np.max(np.abs(C_series(L, (R[0, 0]*H0 + R[0, 1]*H1), (R[1, 0]*H0 + R[1, 1]*H1)) - Cs)) for R in SYMS)
        for name, fn in (("W_KK", W_KK), ("Wbar", Wbar)):
            W0, W1 = fn(L, H0, H1)
            curl = ((fn(L, H0 + d, H1)[1] - fn(L, H0 - d, H1)[1]) - (fn(L, H0, H1 + d)[0] - fn(L, H0, H1 - d)[0])) / (2 * d)
            # periodicity: W(h + 2pi e_mu) - W(h), evaluated near the seam
            p0 = max(np.max(np.abs(np.array(fn(L, H0 + 2*np.pi - 1e-9, H1)) - np.array(fn(L, H0 - 1e-9, H1)))), 0)
            p1 = max(np.max(np.abs(np.array(fn(L, H0, H1 + 2*np.pi - 1e-9)) - np.array(fn(L, H0, H1 - 1e-9)))), 0)
            # h0-variation of the phase at fixed h1: sup over h1 of (max - min over h0) of int_0^{h0} W_0
            phi = np.cumsum(W0, axis=0) * (2 * np.pi / ng)
            var = np.max(np.ptp(phi, axis=0))
            print(f"T5 L={L:2d} {name}: sup|W_0| {np.max(np.abs(W0)):.3e} sup|W_1| {np.max(np.abs(W1)):.3e};"
                  f" max|curl W - C| {np.max(np.abs(curl - Cs)):.1e} (sup|C| {np.max(np.abs(Cs)):.2e});"
                  f" seam jumps {p0:.1e}, {p1:.1e}; sup_h1 osc_h0 int W_0 = {var:.3e}"
                  + (f"; O(2,Z) invariance of C {inv:.1e}" if name == "W_KK" else ""))


def T5b(Ls=(8, 12), N=64):
    """Corrected d5 transport: Z^tr(h) exp(-i int_gamma W.dh), gamma = d5's path (h1 first at h0 = hgrid[0], then h0)."""
    for L in Ls:
        hg, logZ, close0 = d5_transport_logZ(L, N)
        for name, fn in (("W_KK", W_KK), ("Wbar", Wbar)):
            H0, H1 = np.meshgrid(hg, hg, indexing="ij")
            W0, _ = fn(L, H0, H1)
            dh = 2 * np.pi / N
            # trapezoid int_{hg[0]}^{hg[i]} W_0(r, h1) dr, plus the closing step to hg[0] + 2pi
            cum = np.concatenate([np.zeros((1, N)), np.cumsum(0.5 * (W0[1:] + W0[:-1]), axis=0) * dh])
            W0end = fn(L, np.full(N, hg[0] + 2 * np.pi), hg)[0]
            loop = cum[-1] + 0.5 * (W0[-1] + W0end) * dh
            new = wrap(close0.imag - loop)
            print(f"T5b L={L:2d} N={N} {name}: closure phase along h0 before {np.max(np.abs(wrap(close0.imag))):.3e},"
                  f" after the W correction {np.max(np.abs(new)):.3e}  (sign check, with +: {np.max(np.abs(wrap(close0.imag + loop))):.3e})")


if __name__ == "__main__":
    which = sys.argv[1:] or ["T1", "T2", "T0", "T3", "T4", "T5", "T5b"]
    for w in which:
        print(f"===== {w}", flush=True)
        globals()[w]()
        sys.stdout.flush()
