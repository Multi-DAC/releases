"""Writes the certificates of the angles 2 pi k / 108, k = 0, ..., 54, as Lean files. The numbers are guesses; Lean checks them.
Usage: make_points.py FOLDER"""
import sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from mpmath import mp, mpf, mpc, matrix, eye, cos, sin, pi, nint

mp.dps = 50
Z = [(int(nint(cos(pi * k / 432) * 2**69)), int(nint(sin(pi * k / 432) * 2**69))) for k in range(55)]
BLOCKS = ((0, 1), (1, 19), (19, 37), (37, 54), (54, 55))

def X(i, j, z):
    """The release's matrix: 8 slices, 2 spins; slices 2 - i and 5 + j carry the marked link."""
    M = matrix(16, 16)
    for s in range(8):
        a = mpf(1) / 5 if s in (2 - i, 5 + j) else mpf(0); n = (s + 1) % 8; g = z / 2 * (-1 if s == 7 else 1); m = mpf(13) / 10 - cos(a)
        for p in (0, 1):
            M[2*s+p, 2*s+p] += m; M[2*s+p, 2*s+1-p] += sin(a) * (1 - 2 * p)
            for q in (0, 1):
                M[2*s+p, 2*n+q] -= g * (1 if p == q else -1); M[2*n+p, 2*s+q] -= g.conjugate()
    return M

def pack(row, scale):
    return sum((int(nint(v * scale)) + 2**79) << (80 * n) for n, v in enumerate(v for c in row for v in (c.real, c.imag)))

def inverse_root(H):
    w, B = np.linalg.eigh(np.array(H.tolist(), complex)); Q = matrix(((B / np.sqrt(w)) @ B.conj().T).tolist())
    for _ in range(2):                                  # Newton's step doubles the digits
        Q = Q * (3 * eye(16) - H * Q * Q) / 2; Q = (Q + Q.H) / 2
    return Q

def parts(M, Q):
    """The rows of Q and L, the columns of U, and the product of the rounded diagonals, for a given Q."""
    U = (eye(16) + M * Q) / 2; L = matrix(16, 16)
    for c in range(16):
        L[c, c] = mpc(1)
        for a in range(c + 1, 16):
            L[a, c] = U[a, c] / U[c, c]
            for b in range(c, 16): U[a, b] -= L[a, c] * U[c, b]
    l = [pack([L[a, b] for b in range(a + 1)], 2**60) for a in range(16)]; u = [pack([U[b, a] for b in range(a + 1)], 2**71) for a in range(16)]
    re, im = 1, 0
    for a in range(16):
        p = u[a] >> (160 * a); x, y = p % 2**80 - 2**79, (p >> 80) - 2**79; re, im = re * x - im * y, re * y + im * x
    return [pack([Q[a, b] for b in range(16)], 2**60) for a in range(16)], l, u, tuple((2 * v + 2**(71 * 16 - 60)) // 2**(71 * 16 - 59) for v in (re, im))

def cert(i, j, k):
    M = X(i, j, mpc(*Z[k]) / 2**69); return parts(M, inverse_root(M.H * M))

def lean(i, j, k):
    q, l, u, t = cert(i, j, k); f = lambda v: "[" + ", ".join(hex(x) for x in v) + "]"
    return (f"def c{i}{j}_{k} : Cert := ⟨{f(q)},\n  {f(l)},\n  {f(u)}, ⟨{t[0]}, {t[1]}⟩⟩\n"
            f"theorem p{i}{j}_{k} : check {i} {j} (zs {k}) c{i}{j}_{k} = true := by decide +kernel\n")

def one(a): return lean(*a)

if __name__ == "__main__":
    out = Path(sys.argv[1]); out.mkdir(exist_ok=True)
    with Pool(12) as pool:
        for i, j in ((0, 0), (0, 1)):
            text = pool.map(one, [(i, j, k) for k in range(55)])
            for b, (lo, hi) in enumerate(BLOCKS):
                ks = range(lo, hi)
                (out / f"P{i}{j}_{b}.lean").write_text(
                    "import Twist\n\nnamespace Witness\n\n" + "\n".join(text[lo:hi])
                    + f"\ndef cs{i}{j}_{b} : List Cert := [{', '.join(f'c{i}{j}_{k}' for k in ks)}]\n\n"
                    + f"theorem chk{i}{j}_{b} : Chk {i} {j} {lo} cs{i}{j}_{b} := ⟨{', '.join(f'p{i}{j}_{k}' for k in ks)}, trivial⟩\n\nend Witness\n",
                    encoding="utf8", newline="\n")
