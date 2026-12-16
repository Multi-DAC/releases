"""Exact construction of P for the exponent->=7 Beal search over Z[w] (2026-12-15, lane uncond7).

Elements of Z[w] (w = e^{2 pi i/3}, w^2 = -1 - w) are pairs (A, B) meaning A + B w; Python ints throughout.
P(LOGN) = { 6 units } u { a^k : a non-unit, 7 <= k <= KMAX, N(a)^k <= 2^LOGN },  KMAX = min(92, max k with 3^k <= 2^LOGN)
(N(a) >= 3 for every non-unit, so a^k with 3^k > 2^LOGN cannot occur). For LOGN = 147, KMAX = 92 matches cutoff7 (p < 93).
Exponent reduction: a^k with m | k is (a^(k/m))^m, same norm, non-unit base; so P = units u (m-th powers, m in M) where M is
the minimal divisibility cover of [7, KMAX], computed and checked in minimal_exponents().
"""
import math
import numpy as np

UNITS = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]   # 1, w, w^2, -1, -w, -w^2
W = (0, 1)
W2 = (-1, -1)


def emul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def enorm(x):
    a, b = x
    return a * a - a * b + b * b


def conj(x):
    a, b = x
    return (a - b, -b)


def epow(x, e):
    r = (1, 0)
    while e:
        if e & 1:
            r = emul(r, x)
        x = emul(x, x)
        e >>= 1
    return r


def round_div(p, q):
    return (2 * p + q) // (2 * q)


def egcd(x, y):
    """gcd in the Euclidean ring Z[w] (norm-Euclidean)."""
    while y != (0, 0):
        c, d = y
        n = enorm(y)
        num = emul(x, (c - d, -d))           # x * conj(y)
        q = (round_div(num[0], n), round_div(num[1], n))
        qy = emul(q, y)
        r = (x[0] - qy[0], x[1] - qy[1])
        if enorm(r) >= enorm(y):
            raise RuntimeError("Euclid step failed")
        x, y = y, r
    return x


def kmax_for(LOGN, cap=92):
    k = 0
    while 3 ** (k + 1) <= 2 ** LOGN:
        k += 1
    return min(cap, k)


def minimal_exponents(lo, hi):
    M = [k for k in range(lo, hi + 1) if not any(k % d == 0 for d in range(lo, k))]
    uncovered = [k for k in range(lo, hi + 1) if not any(k % m == 0 for m in M)]
    return M, uncovered


def max_norm(m, LOGN):
    """Largest X with X^m <= 2^LOGN (exact)."""
    B = 1 << LOGN
    X = int(round(B ** (1.0 / m))) + 2
    while X ** m > B:
        X -= 1
    while (X + 1) ** m <= B:
        X += 1
    return X


def lattice_nonunits(X):
    """All (a, b) with 3 <= a^2 - ab + b^2 <= X, as int64 numpy arrays."""
    A, Bs = [], []
    bmax = math.isqrt(4 * X // 3) + 2
    for b in range(-bmax, bmax + 1):
        disc = 4 * X - 3 * b * b
        if disc < 0:
            continue
        r = math.isqrt(disc)
        a = np.arange((b - r) // 2 - 1, (b + r) // 2 + 2, dtype=np.int64)
        n = a * a - a * b + b * b
        keep = (n <= X) & (n >= 2)
        A.append(a[keep]); Bs.append(np.full(int(keep.sum()), b, dtype=np.int64))
    return np.concatenate(A), np.concatenate(Bs)


def obj_pow(a, b, e):
    """Vectorised exact power over numpy object arrays (Python ints)."""
    ra = np.ones(len(a), dtype=object); rb = np.zeros(len(a), dtype=object)
    xa, xb = a.astype(object), b.astype(object)
    while e:
        if e & 1:
            ra, rb = ra * xa - rb * xb, ra * xb + rb * xa - rb * xb
        e >>= 1
        if e:
            xa, xb = xa * xa - xb * xb, 2 * xa * xb - xb * xb
    return ra, rb


def build_P(LOGN, drop_m=(), verbose=True):
    """Returns (vals: dict value -> list of reps (base, m); m = 0 marks a unit), info dict."""
    K = kmax_for(LOGN)
    M, unc = minimal_exponents(7, K)
    assert not unc, unc
    vals = {}
    per_m = {}
    for m in M:
        if m in drop_m:
            continue
        X = max_norm(m, LOGN)
        if X < 3:
            per_m[m] = (X, 0, 0)
            continue
        a, b = lattice_nonunits(X)
        ra, rb = obj_pow(a, b, m)
        n0 = len(vals)
        for A_, B_, a_, b_ in zip(ra.tolist(), rb.tolist(), a.tolist(), b.tolist()):
            key = (A_, B_)
            rep = vals.get(key)
            if rep is None:
                vals[key] = [((a_, b_), m)]
            else:
                rep.append(((a_, b_), m))
        per_m[m] = (X, len(a), len(vals) - n0)
        if verbose:
            print(f"  m={m:2d}: N(a) <= {X}, {len(a)} non-unit bases, {len(vals) - n0} new values", flush=True)
    for u in UNITS:
        key = u
        if key in vals:
            vals[key].append((u, 0))
        else:
            vals[key] = [(u, 0)]
    return vals, {"K": K, "M": M, "per_m": per_m}


def split_parts(vals):
    """Pos (B > 0), Zero (B == 0), Neg (B < 0); Pos sorted by norm then coords; check conj: Pos <-> Neg bijection."""
    pos = sorted((v for v in vals if v[1] > 0), key=lambda v: (enorm(v), v))
    zero = sorted((v for v in vals if v[1] == 0), key=lambda v: (abs(v[0]), v[0]))
    nneg = sum(1 for v in vals if v[1] < 0)
    bad = [v for v in pos if conj(v) not in vals]
    badz = [v for v in zero if conj(v) != v]
    assert not bad and not badz and nneg == len(pos), (len(bad), len(badz), nneg, len(pos))
    return pos, zero, nneg


def hashes(seq, Q, R):
    return np.fromiter(((a + b * R) % Q for a, b in seq), dtype=np.uint32, count=len(seq))


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def prev_prime(n):
    while not is_prime(n):
        n -= 1
    return n
