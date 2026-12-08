r"""A2 (Clawd, 2026-12-07): check the theta-quotient form of the twisted Kronecker sum used in a2_kron.py.

K(W) = sum_{j,k} e^{2 pi i (j a + k b)} / (W - j - k T),  0 < a < 1, Im T > 0  (rows summed symmetrically, as in a2_kron)
Claim (from the multipliers K(W+1) = e^{2 pi i a} K, K(W+T) = e^{2 pi i b} K and residue 1 at W = 0):
     K(W) = e^{2 pi i a W} th1'(0) th1(W + xi) / (th1(W) th1(xi)),   xi = a T - b,   th1(u) = jtheta(1, pi u, e^{i pi T}).
Control that can fail: the same with xi = a T + b.
"""
import os
import sys
import numpy as np
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from a2_kron import row_sum


def K_rows(W, a, b, T, kmax=60):
    W = np.atleast_1d(np.asarray(W, dtype=complex))
    return sum(np.exp(2j * np.pi * k * b) * row_sum(W - k * T, a) for k in range(-kmax, kmax + 1))


def K_theta(W, a, b, T, sign=-1):
    q = mp.exp(1j * mp.pi * T)
    th = lambda u: mp.jtheta(1, mp.pi * u, q)
    dth0 = mp.pi * mp.jtheta(1, 0, q, 1)
    xi = a * T + sign * b
    return complex(mp.exp(2j * mp.pi * a * W) * dth0 * th(W + xi) / (th(W) * th(xi)))


def main():
    rng = np.random.default_rng(7)
    worst, worst_c = 0.0, 0.0
    for _ in range(12):
        T = complex(rng.uniform(-0.8, 0.8), rng.uniform(0.4, 1.6))
        a, b = rng.uniform(0.05, 0.95), rng.uniform(0.0, 1.0)
        W = complex(rng.uniform(-0.9, 0.9), rng.uniform(-0.9, 0.9))
        kr = K_rows(W, a, b, T)[0]
        worst = max(worst, abs(kr - K_theta(W, a, b, T)) / abs(kr))
        worst_c = max(worst_c, abs(kr - K_theta(W, a, b, T, sign=+1)) / abs(kr))
    print(f"theta form vs row sums, 12 random (T, a, b, W): max rel diff {worst:.1e}; control xi = aT + b: {worst_c:.1e}")


if __name__ == "__main__":
    main()
