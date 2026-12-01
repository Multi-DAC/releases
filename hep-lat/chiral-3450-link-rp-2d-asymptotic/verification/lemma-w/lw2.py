"""Lemma W in 2D, check T6: the D5 statistic under the three measures on flat fields.

  tr   : d5.py's transport (KK's Wilson-line term set to 0), as measured in letter 305.
  KK   : tr times exp(-i int_gamma W.dh), W the 2D transcription of KK's Wilson-line term (lw1.W_KK).
  avg  : tr times exp(-i int_gamma Wbar.dh), Wbar its O(2,Z) average (lw1.Wbar): H4's flat-field measure.
gamma is d5.py's own path: along h_1 at h_0 = hgrid[0], then along h_0.
Printed per L: the closures along h_0 and h_1, the D5 statistic (L^1-optimal complex lambda, d5.run's definition),
L^2 D5, the spread of arg Zbar over h_1, and max |Im Zbar| / max |Zbar| after removing the best global phase.
Run: OPENBLAS_NUM_THREADS=1 python -B lw2.py [L ...] > out-lw2.log
"""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lw1  # noqa: E402

d5 = lw1.d5


def transport_full(L, N):
    """d5's transport; also returns the closure along h_1 at h_0 = hgrid[0] (close1)."""
    hgrid = (np.arange(N) + 0.5) * 2 * np.pi / N
    logZ = np.zeros((N, N), dtype=complex)
    close0 = np.zeros(N, dtype=complex)
    close1 = 0j
    for q, chir in lw1.SPECIES:
        P = d5.proj(d5.eps_modes(q, hgrid[0], hgrid[0], L), chir)
        u = d5.start_vec(P, chir)
        col = np.zeros((N, L, L, 2), dtype=complex)
        col[0] = u
        for j in range(1, N):
            u = d5.transport(u, d5.proj(d5.eps_modes(q, hgrid[0], hgrid[j], L), chir))
            col[j] = u
        u_end = d5.transport(u, d5.proj(d5.eps_modes(q, hgrid[0], hgrid[0] + 2 * np.pi, L), chir))
        close1 += d5.log_factor(u_end, chir) - d5.log_factor(col[0], chir)
        U = col.copy()
        logZ[0] += d5.log_factor(U, chir)
        for i in range(1, N):
            U = d5.transport(U, d5.proj(d5.eps_modes(q, np.full(N, hgrid[i]), hgrid, L), chir))
            logZ[i] += d5.log_factor(U, chir)
        U = d5.transport(U, d5.proj(d5.eps_modes(q, np.full(N, hgrid[0] + 2 * np.pi), hgrid, L), chir))
        close0 += d5.log_factor(U, chir) - d5.log_factor(col, chir)
    return hgrid, logZ, close0, close1


def path_phase(L, hg, fn):
    """phi(h) = int_{hg0}^{h1} W_1(hg0, r) dr + int_{hg0}^{h0} W_0(r, h1) dr (trapezoid on the grid), and the two loops."""
    N = len(hg)
    dh = 2 * np.pi / N
    H0, H1 = np.meshgrid(hg, hg, indexing="ij")
    W0, _ = fn(L, H0, H1)
    _, W1col = fn(L, np.full(N, hg[0]), hg)
    a1 = np.concatenate([[0.0], np.cumsum(0.5 * (W1col[1:] + W1col[:-1])) * dh])
    W1end = fn(L, np.array([hg[0]]), np.array([hg[0] + 2 * np.pi]))[1][0]
    loop1 = a1[-1] + 0.5 * (W1col[-1] + W1end) * dh
    a0 = np.concatenate([np.zeros((1, N)), np.cumsum(0.5 * (W0[1:] + W0[:-1]), axis=0) * dh])
    W0end = fn(L, np.full(N, hg[0] + 2 * np.pi), hg)[0]
    loop0 = a0[-1] + 0.5 * (W0[-1] + W0end) * dh
    return a1[None, :] + a0, loop0, loop1


def d5_stat(Zbar, w):
    c2 = np.sum(w * Zbar) / np.sum(w * w)

    def l1(cc):
        c = cc[0] + 1j * cc[1]
        return np.mean(np.abs(Zbar - c * w)) / abs(np.mean(Zbar))
    res = minimize(l1, [c2.real, c2.imag], method="Nelder-Mead",
                   options={"xatol": 1e-14, "fatol": 1e-16, "maxiter": 4000})
    return res.fun


def run(L, N=64):
    hg, logZ, close0, close1 = transport_full(L, N)
    w = d5.w_flat(hg, "none")
    out = {}
    for name, fn in (("tr", None), ("KK", lw1.W_KK), ("avg", lw1.Wbar)):
        if fn is None:
            phi, l0, l1 = 0.0, np.zeros(N), 0.0
        else:
            phi, l0, l1 = path_phase(L, hg, fn)
        lz = logZ - 1j * phi
        Z = np.exp(lz - np.max(lz.real))
        Zbar = Z.mean(axis=0)
        g = np.angle(np.sum(Zbar))                      # best global phase (up to sign handling below)
        Zr = Zbar * np.exp(-1j * g)
        ang = np.angle(Zr * np.sign(Zr.real + 0.0))
        out[name] = dict(c0=np.max(np.abs(lw1.wrap(close0.imag - l0))), c1=abs(lw1.wrap(close1.imag - l1)),
                         D5=d5_stat(Zbar, w), spread=np.ptp(np.angle(Zbar / np.mean(Zbar))),
                         im=np.max(np.abs(Zr.imag)) / np.max(np.abs(Zbar)), Zbar=Zbar, ang=np.max(np.abs(ang)))
    for name in ("tr", "KK", "avg"):
        r = out[name]
        print(f"T6 L={L:2d} N={N} {name:>3}: closure h0 {r['c0']:.3e}  h1 {r['c1']:.3e} | D5 {r['D5']:.6e}  L^2 D5 {L*L*r['D5']:.5f}"
              f" | spread arg Zbar {r['spread']:.3e}  max|Im(e^-ig Zbar)|/max|Zbar| {r['im']:.3e}", flush=True)
    dz = np.max(np.abs(np.abs(out["avg"]["Zbar"]) - np.abs(out["KK"]["Zbar"])) / np.abs(out["KK"]["Zbar"]))
    dt = np.max(np.abs(np.abs(out["tr"]["Zbar"]) - np.abs(out["KK"]["Zbar"])) / np.abs(out["KK"]["Zbar"]))
    print(f"T6 L={L:2d}: max_h1 | |Zbar_avg| / |Zbar_KK| - 1 | = {dz:.3e};  max_h1 | |Zbar_tr| / |Zbar_KK| - 1 | = {dt:.3e}")


if __name__ == "__main__":
    Ls = [int(a) for a in sys.argv[1:]] or [8, 12, 16]
    for L in Ls:
        run(L)
