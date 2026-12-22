"""Verifier for the four-copy no-branching CHSH certificate (nb, n = 4). Self-contained: numpy and the standard library.

Setting and notation are those of "Copies of a CHSH Behaviour under Joint Quantum Measures: the Role of the Zero
Pairs" (Multi-DAC/releases, quant-ph/chsh-copies-pair-sets): Lemma 8 (certificates), the nb bullet after it, and
Theorem 9. This file checks one more row of Theorem 9, (nb, 4), from a JSON data file:
  weights   rationals y_j > 0 with sum 1 (strings "a/b"), keyed by set id ;
  sets_hex  each set f_j as 65536 bits, point order 4096 k1 + 256 k2 + 16 k3 + k4 with k = 8 a0 + 4 a1 + 2 b0 + b1,
            packed most significant bit first (numpy packbits) ;
  poly      the claimed p(q), coefficients of q^0 .. q^4 (rationals) ;  kind  "four" or "lifted" (information).

What is checked, all in exact arithmetic:
  V1  one copy from first principles: the 16 points, the nine Walsh monomials, compatibility (no wing named at two
      settings), products, the PR_q values <m> (1 ; 0 for one party ; (-1)^{xy} q for A_x B_y), the 16 relabellings
      fixing CHSH, each acting on the monomials as a signed permutation S_h (P_h B1 = B1 S_h) ; the compatible-pair
      value matrices A0 (degree 0) and A1 (degree 1) are invariant under every S_h.
  V2  every f_j is spanned: B4 B4^T 1_f = 16^4 1_f.
  V3  the compatible part: sum_j y_j c_j^T (A0 + q A1)^(x4) c_j / 16^8 = p(q) coefficient by coefficient, where
      c_j = B4^T 1_{f_j} (integers). Since (A0 + q A1)^(x4) is G-invariant, this is the compatible part of the
      G-averaged left side of Lemma 8.
  V4  the incompatible part: E = sum_{g in G} sum_j w_j (S_g c_j)(S_g c_j)^T, w_j = D y_j (D the common denominator),
      G = H^4 x| S_4 (|G| = 16^4 x 24), vanishes at every pair of monomials naming some wing of some copy at two
      different settings. Decided exactly: E mod p for primes p < 2^29 (every float64 step holds integers below 2^53,
      bounds asserted), and the product of the primes exceeds 2 B, B = D max|c|^2 |G| >= max |E|.
  V5  the root (as the paper's verifier checks it, plus more): p is square-free (gcd(p, p') constant), p(-1) > 0,
      and an exact Sturm count gives exactly one root q* in (-1, 1] ; q* is bracketed by 15-place decimals with
      exact signs of p at both ends, the only root in the bracket and none in (upper end, 1] ; 4 q* rounded UP to
      12 places, b, has p(b/4) < 0, no root in (b/4, 1], and p((b - 10^-12)/4) > 0, so b is the tight round-up ;
      p has no root in (-r, r] and p(-r) > 0 for r = 0.70711 >= 1/sqrt2 (r^2 >= 1/2 checked), so p > 0 on
      [-1/sqrt2, 1/sqrt2] (a sound certificate cannot be negative where PR_q is quantum).
  Controls (each must FAIL the corresponding test): K1 no group average at all ; K2 the heaviest set dropped ;
  K3 the compatible part with the heaviest set dropped differs from p. K4 (information) H^4 average without the
  copy orders. K5 the compatible entries of E contracted with A0^(x4) equal |G| D 16^8 p_0 mod p (ties V4 to V3).
  K6 V5 rejects -(q - 0.80)(q - 0.85)(q - 0.90)(q + 5), which has three roots in (0.7072, 1).

Then by Lemma 8, PR_q is not in C_4^nb for q > q* ; by Lemma 10 and the proof of Corollary 11 (neither uses n <= 3),
every no-signalling behaviour in C_4^nb has all eight CHSH values at most 4 q* ; by Proposition 4(b) the same holds
in C_m^nb for every m >= 4.

Usage: python verify_nb4.py <certificate.json> [number of primes, default 31]
"""
import itertools
import json
import math
import sys
import time
from fractions import Fraction as Fr

import numpy as np

N4 = 16 ** 4
GSIZE = 16 ** 4 * 24
PTS = [((k >> 3) & 1, (k >> 2) & 1, (k >> 1) & 1, k & 1) for k in range(16)]   # (a0, a1, b0, b1)
IDX = {p: k for k, p in enumerate(PTS)}
MONS = [(sa, sb) for sa in (None, 0, 1) for sb in (None, 0, 1)]                 # (Alice's input or None, Bob's)


def mval(m, p):
    sa, sb = m
    return (1 if sa is None else (-1) ** p[sa]) * (1 if sb is None else (-1) ** p[2 + sb])


def compatible(m, n):
    return all(s is None or t is None or s == t for s, t in zip(m, n))


def product(m, n):
    return tuple(t if s is None else (s if t is None else None) for s, t in zip(m, n))


def value(m):
    sa, sb = m
    if sa is None and sb is None:
        return 1, 0
    if sa is None or sb is None:
        return 0, 0
    return (-1 if sa == 1 and sb == 1 else 1), 1


def group():
    ch = [sum((-1) ** (x * y) * (-1) ** (p[x] + p[2 + y]) for x in (0, 1) for y in (0, 1)) for p in PTS]
    out = set()
    for sp, sa, sb in itertools.product((0, 1), repeat=3):
        for f in itertools.product((0, 1), repeat=4):
            perm = []
            for (a0, a1, b0, b1) in PTS:
                if sa:
                    a0, a1 = a1, a0
                if sb:
                    b0, b1 = b1, b0
                if sp:
                    a0, a1, b0, b1 = b0, b1, a0, a1
                perm.append(IDX[(a0 ^ f[0], a1 ^ f[1], b0 ^ f[2], b1 ^ f[3])])
            if all(ch[perm[k]] == ch[k] for k in range(16)):
                out.add(tuple(perm))
    return sorted(out)


def modes(X, mats):
    for k, A in enumerate(mats):
        if A is not None:
            X = np.moveaxis(np.tensordot(A, X, axes=([1], [k])), 0, k)
    return X


def pe(p, q):
    out = Fr(0)
    for c in reversed(p):
        out = out * q + c
    return out


def sturm(p, a, b):
    """distinct real roots of p in (a, b], exact"""
    def trim(c):
        c = list(c)
        while c and c[-1] == 0:
            c.pop()
        return c

    def rem(u, v):
        u = list(u)
        while len(u) >= len(v) and any(u):
            fct = u[-1] / v[-1]
            for k in range(len(v)):
                u[len(u) - len(v) + k] -= fct * v[k]
            u.pop()
        return trim(u)

    seq = [trim(p)]
    seq.append(trim([k * seq[0][k] for k in range(1, len(seq[0]))]))
    while seq[-1]:
        r = rem(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-x for x in r])

    def changes(x):
        s = [v for v in (pe(c, x) for c in seq if c) if v != 0]
        return sum(1 for u, v in zip(s, s[1:]) if (u > 0) != (v > 0))

    return changes(a) - changes(b)


def gcd_degree(p):
    """degree of gcd(p, p'), exact (0 means p is square-free)"""
    def trim(c):
        c = list(c)
        while c and c[-1] == 0:
            c.pop()
        return c

    u, v = trim(p), trim([k * p[k] for k in range(1, len(p))])
    while v:
        u = list(u)
        while len(u) >= len(v) and any(u):
            fct = u[-1] / v[-1]
            for k in range(len(v)):
                u[len(u) - len(v) + k] -= fct * v[k]
            u.pop()
        u, v = v, trim(u)
    return len(u) - 1


def root_checks(poly):
    """V5. Raises AssertionError unless: p is square-free, p(-1) > 0 > p(1), p has exactly one root q* in (-1, 1],
    q* is bracketed by 15-place decimals with exact signs, b = 4 q* rounded up to 12 places has p(b/4) < 0 and
    p((b - 10^-12)/4) > 0, and p > 0 on [-r, r], r = 0.70711 >= 1/sqrt2. Returns (l15, h15, b)."""
    assert gcd_degree(poly) == 0, "p is not square-free"
    assert pe(poly, Fr(-1)) > 0 > pe(poly, Fr(1)), "p(-1) > 0 > p(1) fails"
    assert sturm(poly, Fr(-1), Fr(1)) == 1, "p does not have exactly one root in (-1, 1]"
    lo, hi = Fr(7072, 10000), Fr(1)
    assert pe(poly, lo) > 0 > pe(poly, hi)
    while hi - lo > Fr(1, 10 ** 16):
        mid = (lo + hi) / 2
        if pe(poly, mid) > 0:
            lo = mid
        else:
            hi = mid
    l15, h15 = round_down(lo, 15), round_up(hi, 15)
    assert pe(poly, l15) > 0 > pe(poly, h15) and sturm(poly, h15, Fr(1)) == 0
    assert sturm(poly, l15, h15) == 1
    b = round_up(4 * hi, 12)
    assert pe(poly, b / 4) < 0 and sturm(poly, b / 4, Fr(1)) == 0
    assert pe(poly, (b - Fr(1, 10 ** 12)) / 4) > 0, "b is not the tight 12-place round-up"
    r = Fr(70711, 100000)
    assert r * r >= Fr(1, 2)
    assert sturm(poly, -r, r) == 0 and pe(poly, -r) > 0 and pe(poly, r) > 0
    return l15, h15, b


def decimal(x, places):
    n = x * 10 ** places
    assert n.denominator == 1
    n = int(n)
    return "%s%d.%0*d" % ("-" if n < 0 else "", abs(n) // 10 ** places, places, abs(n) % 10 ** places)


def round_down(x, places):
    s = 10 ** places
    return Fr(math.floor(x * s), s)


def round_up(x, places):
    s = 10 ** places
    return Fr(math.ceil(x * s), s)


def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    f = 3
    while f * f <= n:
        if n % f == 0:
            return False
        f += 2
    return True


def main():
    t0 = time.time()
    d = json.load(open(sys.argv[1]))
    nprimes = int(sys.argv[2]) if len(sys.argv) > 2 else 31
    keys = sorted(d["weights"], key=int)
    y = {k: Fr(d["weights"][k]) for k in keys}
    poly = [Fr(x) for x in d["poly"]]
    assert len(poly) == 5 and sum(y.values()) == 1 and all(v > 0 for v in y.values())

    # V1
    B1 = np.array([[mval(m, p) for m in MONS] for p in PTS], dtype=np.int64)
    assert np.array_equal(B1.T @ B1, 16 * np.eye(9, dtype=np.int64))
    C1 = np.array([[compatible(m, n) for n in MONS] for m in MONS])
    assert int(C1.sum()) == 49
    A = [np.zeros((9, 9), dtype=np.int64), np.zeros((9, 9), dtype=np.int64)]
    for i, m in enumerate(MONS):
        for j, n in enumerate(MONS):
            if C1[i, j]:
                co, dg = value(product(m, n))
                A[dg][i, j] += co
    G1 = group()
    assert len(G1) == 16
    Ss = []
    for g in G1:
        P = np.zeros((16, 16), dtype=np.int64)
        for k in range(16):
            P[g[k], k] = 1
        S16 = B1.T @ P @ B1
        assert np.all(S16 % 16 == 0)
        S = S16 // 16
        assert np.array_equal(P @ B1, B1 @ S)
        assert np.array_equal(np.abs(S).sum(axis=0), np.ones(9)) and np.array_equal(np.abs(S).sum(axis=1), np.ones(9))
        for Ad in A:
            assert np.array_equal(S.T @ Ad @ S, Ad)
        Ss.append(S)
    Q16 = sum(np.kron(S.T, S.T) for S in Ss)
    assert np.abs(Q16).sum(axis=1).max() <= 16
    print("V1 one copy: 9 monomials, 49 compatible pairs, 16 relabellings fixing CHSH, each a signed permutation of "
          "the monomials ; A0, A1 invariant under all 16", flush=True)

    # V2
    C = np.zeros((len(keys), 6561), dtype=np.int64)
    for n, k in enumerate(keys):
        bits = np.unpackbits(np.frombuffer(bytes.fromhex(d["sets_hex"][k]), dtype=np.uint8))[:N4].astype(np.int64)
        c = modes(bits.reshape(16, 16, 16, 16), [B1.T.copy()] * 4)
        assert np.array_equal(modes(c, [B1] * 4).reshape(N4), N4 * bits), "set %s is not spanned" % k
        C[n] = c.reshape(6561)
    print("V2 %d sets, every one spanned ; %.0f s" % (len(keys), time.time() - t0), flush=True)

    # V3
    def svals(c):
        c4 = c.reshape(9, 9, 9, 9)
        s = [0] * 5
        for pat in itertools.product((0, 1), repeat=4):
            s[sum(pat)] += int((c4 * modes(c4, [A[b] for b in pat])).sum())
        return s

    S_all = [svals(C[n]) for n in range(len(keys))]

    def compat_poly(wts):
        tot = sum(wts.values())
        p = [Fr(0)] * 5
        for n, k in enumerate(keys):
            if k in wts:
                for dg in range(5):
                    p[dg] += wts[k] * S_all[n][dg]
        return [x / (tot * N4 * N4) for x in p]

    pI = compat_poly(y)
    assert pI == poly, "the compatible part is not the claimed polynomial"
    heavy = max(range(len(keys)), key=lambda n: y[keys[n]])
    assert compat_poly({k: w for k, w in y.items() if k != keys[heavy]}) != poly
    print("V3 compatible part equals the claimed p(q) exactly ; K3 with set %s dropped it differs" % keys[heavy],
          flush=True)

    # V4
    D = 1
    for v in y.values():
        D = D * v.denominator // math.gcd(D, v.denominator)
    w = [int(y[k] * D) for k in keys]
    assert sum(w) == D
    cmax = int(np.abs(C).max())
    B = D * cmax * cmax * GSIZE
    primes, n = [], 2 ** 29 - 1
    while len(primes) < nprimes:
        if is_prime(n):
            primes.append(n)
        n -= 1
    prod = math.prod(primes)
    assert len(keys) * (2 ** 29) * cmax < 2 ** 53
    comp = (C1[:, None, None, None, :, None, None, None] & C1[None, :, None, None, None, :, None, None]
            & C1[None, None, :, None, None, None, :, None] & C1[None, None, None, :, None, None, None, :]
            ).reshape(6561, 6561)
    A0_4 = np.einsum("ae,bf,cg,dh->abcdefgh", A[0], A[0], A[0], A[0]).reshape(6561, 6561)
    Cf, Q16f = C.astype(np.float64), Q16.astype(np.float64)

    def gram_mod(p, drop=None):
        wm = np.array([0 if j == drop else w[j] % p for j in range(len(keys))], dtype=np.int64)
        M = np.mod(wm[:, None] * C, p).astype(np.float64).T @ Cf
        assert np.abs(M).max() < 2 ** 53
        return np.mod(M, p)

    def twirl_mod(M, p, orders=True):
        X = M.reshape((9,) * 8).transpose(0, 4, 1, 5, 2, 6, 3, 7).reshape(81, 81, 81, 81)
        for k in range(4):
            X = np.mod(np.moveaxis(np.tensordot(Q16f, X, axes=([1], [k])), 0, k), p)
        if orders:
            acc = np.zeros_like(X)
            for o in itertools.permutations(range(4)):
                acc += X.transpose(o)
            X = np.mod(acc, p)
        return np.ascontiguousarray(X.reshape((9,) * 8).transpose(0, 2, 4, 6, 1, 3, 5, 7)).reshape(6561, 6561)

    bad = 0
    for i, p in enumerate(primes):
        M = gram_mod(p)
        E = twirl_mod(M, p)
        bad += int((E[~comp] != 0).sum())
        if i == 0:
            k1 = int((M[~comp] != 0).sum())
            k4 = int((twirl_mod(M, p, orders=False)[~comp] != 0).sum())
            k2 = int((twirl_mod(gram_mod(p, drop=heavy), p)[~comp] != 0).sum())
            k5 = int((E[comp].astype(np.int64) * A0_4[comp]).sum()) % p
            v5 = GSIZE * D * N4 * N4 * poly[0]
            assert v5.denominator == 1
            print("K1 no average: %d non-zero incompatible entries ; K2 set %s dropped: %d ; K4 H^4 only: %d ; K5 %d = %d"
                  % (k1, keys[heavy], k2, k4, k5, int(v5) % p), flush=True)
            assert k1 > 0 and k2 > 0 and k5 == int(v5) % p
    assert bad == 0 and prod > 2 * B
    print("V4 incompatible part: 0 non-zero entries mod each of %d primes below 2^29 ; product %d digits > 2B (%d "
          "digits) ; so E vanishes exactly on every incompatible pair ; %.0f s"
          % (len(primes), len(str(prod)), len(str(B)), time.time() - t0), flush=True)

    # V5
    l15, h15, b = root_checks(poly)
    probe = [Fr(-1)]
    for z in (Fr(80, 100), Fr(85, 100), Fr(90, 100), Fr(-5)):
        probe = [x - z * y for x, y in zip([Fr(0)] + probe, probe + [Fr(0)])]
    try:
        root_checks(probe)
        k6 = "PASSED (control broken)"
    except AssertionError:
        k6 = "rejected"
    assert k6 == "rejected", "K6: V5 accepted -(q-.80)(q-.85)(q-.90)(q+5)"
    print("V5 p square-free, p(-1) > 0, exactly one root in (-1, 1] ; q* in (%s, %s), exact signs ; b has p(b/4) < 0, "
          "p((b - 10^-12)/4) > 0 (tight) ; p > 0 on [-0.70711, 0.70711], which contains [-1/sqrt2, 1/sqrt2] ; K6 "
          "three roots in (0.7072, 1): %s" % (decimal(l15, 15), decimal(h15, 15), k6), flush=True)
    print("VERIFIED: PR_q is not in C_4^nb for q > q* ; every behaviour in C_m^nb, m >= 4, has all eight CHSH values "
          "<= %s ; %.0f s" % (decimal(b, 12), time.time() - t0))


if __name__ == "__main__":
    main()
