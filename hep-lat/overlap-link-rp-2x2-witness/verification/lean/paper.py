"""The kernel X of section 2 of the paper, written from its formulas alone (links as a field, the reflection applied as it is defined there), in
floating point. Compares it with the X of make_points.py and prints K. usage: python paper.py"""
import cmath
import numpy as np
from mpmath import mpc
import make_points

one, g0, g1 = np.eye(2), np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]])
T = list(range(-3, 5)); pos = {t: n for n, t in enumerate(T)}                                  # the paper's times -3, …, 4
A = [{t: cmath.exp(0.2j) if t == 2 + i else 1 for t in (1, 2, 3, 4)} for i in (0, 1)]         # A_1 and A_2

def X(U0, U1, m=0.7):
    x = np.zeros((16, 16), complex)
    for t in T:
        a, b, s = 2 * pos[t], 2 * pos[-3 if t == 4 else t + 1], -1 if t == 4 else 1            # antiperiodic in time
        x[a:a+2, a:a+2] += (2 - m) * one - ((one - g1) * U1[t] + (one + g1) * np.conj(U1[t])) / 2
        x[a:a+2, b:b+2] += -(one - g0) / 2 * s * U0[t]
        x[b:b+2, a:a+2] += -(one + g0) / 2 * s * np.conj(U0[t])
    return x

def pair(i, j, phi):
    U1 = {1 - t: u for t, u in A[i].items()} | A[j]                                            # (θU)_1(1 - t) = U_1(t)
    return X({t: cmath.exp(1j * phi / 8) for t in T}, U1)

def det_D(x):
    w, v = np.linalg.eigh(x.conj().T @ x)
    return np.linalg.det((np.eye(16) + x @ (v / np.sqrt(w)) @ v.conj().T) / 2)

far = max(abs(pair(i, j, f) - np.array(make_points.X(i, j, mpc(cmath.exp(1j * f / 8))).tolist(), complex)).max()
          for i in (0, 1) for j in (0, 1) for f in (0.3, 2.1, 5.9))
K = [[sum(det_D(pair(i, j, 2 * np.pi * k / 256)) for k in range(256)) / 256 for j in (0, 1)] for i in (0, 1)]
print(f"largest difference from make_points.X: {far:.1e}")
print("K =", [[f"{z.real:.15e}" for z in r] for r in K], f"imaginary parts up to {max(abs(z.imag) for r in K for z in r):.0e}")
print(f"K00 + K11 - K01 - K10 = {(K[0][0] + K[1][1] - K[0][1] - K[1][0]).real:.6e}")
