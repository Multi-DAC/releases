"""Second verifier for the no-branching (nb) certificates, n = 2, 3, 4, by orbit sums in integers (no primes).

Setting: "Copies of a CHSH behaviour under joint quantum measures" (quant-ph/chsh-copies-pair-sets), Lemma 8. For a
data file with spanned sets f_j, weights y_j and a polynomial p it decides, in exact arithmetic, whether
    sum_j y_j (1/|G|) sum_{g in G} K(1_{g f_j}, 1_{g f_j}) = p(q)
for every bilinear K on W_n with (i) for PR_q^(xn) and (ii-nb).

Route. c(f) = vector of the 9^n monomial sums over f, so 1_f = 16^-n sum_m c_m(f) m. A relabelling h of one copy acts on
the nine monomials as a signed permutation U_h. The average of U_h M U_h^T over the 16 relabellings that fix PR_q maps
the 9 x 9 matrices onto the span of a few {-1, 0, 1} matrices O_a with disjoint supports (found below, not assumed),
each supported on compatible pairs only or on incompatible pairs only. So the G-average of sum_j y_j c(f_j) c(f_j)^T is
fixed by the numbers
    s(a_1..a_n) = sum_j y_j sum_{perm} c(f_j)^T (O_{a_perm(1)} x ... x O_{a_perm(n)}) c(f_j),
one for each multiset {a_1..a_n}. It vanishes at every incompatible pair of monomials if and only if s = 0 for every
multiset with an incompatible member; and the other multisets give p, because there K(m, m') = <m m'>.

Checks: O  the one-copy facts, from the definitions ; S  every f_j spanned, y_j > 0, sum y_j = 1 ; I  s = 0 for every
incompatible multiset ; P  the polynomial equals the file's, square-free, positive at -1, one root in (-1, 1] (Sturm),
and the six-decimal bound b has p(b/4) < 0 < p((b - 10^-6)/4).
Controls that must fail: K1  first weight changed by 1/1000 (I must fail) ; K2  one point of the first set flipped (S must
fail) ; K3  the average over the copy permutations left out (I must fail).

Usage: python -I -B -X utf8 verify_nb_orbits.py nb2_identity.json nb3_identity.json nb4_identity.json
"""
import itertools
import json
import math
import sys
import time
from fractions import Fraction as Fr

import numpy as np

PTS = list(itertools.product((0, 1), repeat=4))                                  # (a0, a1, b0, b1), index k
MONS = [(s, t) for s in (None, 0, 1) for t in (None, 0, 1)]                      # (setting of A or None, of B or None)


def mon(m, p):
    e = (p[m[0]] if m[0] is not None else 0) + (p[2 + m[1]] if m[1] is not None else 0)
    return -1 if e % 2 else 1


B1 = np.array([[mon(m, p) for m in MONS] for p in PTS], dtype=np.int64)          # 16 x 9


def compatible(m, k):
    return all(x is None or y is None or x == y for x, y in zip(m, k))


def pr_mean(fun, x, y):
    """Mean of fun(a, b) in PR_q at settings (x, y), as (constant term, coefficient of q)."""
    c0 = sum(Fr(fun(a, b), 4) for a in (0, 1) for b in (0, 1))
    c1 = sum(Fr(fun(a, b) * (-1) ** (a + b + x * y), 4) for a in (0, 1) for b in (0, 1))
    return c0, c1


def pair_mean(m, k):
    """<m k> in PR_q for a compatible pair; the same at every joint setting that carries both (asserted)."""
    vals = set()
    for x, y in itertools.product((0, 1), repeat=2):
        if all(s in (None, x) for s in (m[0], k[0])) and all(t in (None, y) for t in (m[1], k[1])):
            ea = (m[0] is not None) + (k[0] is not None)
            eb = (m[1] is not None) + (k[1] is not None)
            vals.add(pr_mean(lambda a, b: (-1) ** (a * ea + b * eb), x, y))
    assert len(vals) == 1
    return vals.pop()


def one_copy():
    """The 16 relabellings that fix PR_q, their signed permutations, and the orbit matrices O_a."""
    events = [(x, y, a, b) for x, y, a, b in itertools.product((0, 1), repeat=4)]
    ind = {e: tuple(int(p[e[0]] == e[2] and p[2 + e[1]] == e[3]) for p in PTS) for e in events}
    prob = {e: (e[2] + e[3] + e[0] * e[1]) % 2 for e in events}                  # PR_q(e) = (1 + q (-1)^prob)/4
    back = {v: e for e, v in ind.items()}
    good, total = [], 0
    for swap, sa, sb in itertools.product((0, 1), repeat=3):
        for fl in itertools.product((0, 1), repeat=4):
            def act(p):
                a, b = (p[2:], p[:2]) if swap else (p[:2], p[2:])
                a, b = (a[::-1] if sa else a), (b[::-1] if sb else b)
                return tuple(v ^ f for v, f in zip(a + b, fl))
            perm = [PTS.index(act(p)) for p in PTS]
            total += 1
            img = {}
            for e in events:
                v = [0] * 16
                for k in range(16):
                    v[perm[k]] = ind[e][k]
                img[e] = back[tuple(v)]                                          # events go to events, or KeyError
            if all(prob[img[e]] == prob[e] for e in events):
                good.append(perm)
    assert total == 128 and len({tuple(g) for g in good}) == 16
    signed = []
    for perm in good:                                                            # U_h: sums over h f from sums over f
        U = np.zeros((9, 9), dtype=np.int64)
        for i in range(9):
            col = B1[perm, i]                                                    # the monomial i at the image points
            hit = [(j, s) for j in range(9) for s in (1, -1) if np.array_equal(col, s * B1[:, j])]
            assert len(hit) == 1
            U[i, hit[0][0]] = hit[0][1]
        for v in ind.values():                                                   # literal check on all 16 events
            w = np.zeros(16, dtype=np.int64)
            w[perm] = v
            assert np.array_equal(B1.T @ w, U @ (B1.T @ np.array(v)))
        signed.append(U)
    mats = []
    for i, j in itertools.product(range(9), repeat=2):
        E = np.zeros((9, 9), dtype=np.int64)
        E[i, j] = 1
        R = sum(U @ E @ U.T for U in signed)
        if R.any():
            top = np.abs(R).max()
            assert set(np.unique(np.abs(R))) <= {0, top}
            O = R // top
            if not any(np.array_equal(O, X) or np.array_equal(O, -X) for X in mats):
                mats.append(O)
    assert (sum(np.abs(O) for O in mats) <= 1).all()                             # disjoint supports
    kinds, vals = [], []
    for O in mats:
        cells = [(i, j) for i in range(9) for j in range(9) if O[i, j]]
        comp = {compatible(MONS[i], MONS[j]) for i, j in cells}
        assert len(comp) == 1
        kinds.append(comp.pop())
        if kinds[-1]:
            v = {tuple(int(O[i, j]) * t for t in pair_mean(MONS[i], MONS[j])) for i, j in cells}
            assert len(v) == 1                                                   # <m m'> is constant on the orbit
            vals.append(v.pop())
        else:
            vals.append(None)
    return mats, kinds, vals


def load(path):
    d = json.load(open(path, encoding="utf-8"))
    n = {512: 2, 24576: 3, 1572864: 4}[d["group_size"]]
    raw = d["sets"] if "sets" in d else d["sets_hex"]
    sets = {}
    for key, s in raw.items():
        if n == 4:
            bits = np.unpackbits(np.frombuffer(bytes.fromhex(s), dtype=np.uint8)).astype(np.int64)
        else:
            bits = np.array([int(ch) for ch in s], dtype=np.int64)
        assert bits.size == 16 ** n
        if n == 2:                                                               # L = uA1 + 4 uB1 + 16 uA2 + 64 uB2
            t = bits.reshape(4, 4, 4, 4)                                         # axes uB2, uA2, uB1, uA1
            bits = t.transpose(3, 2, 1, 0).reshape(256)                          # k = 4 uA + uB for each copy
        sets[key] = bits.reshape((16,) * n)
    keys = sorted(sets, key=int)
    assert set(keys) == set(d["weights"])
    return n, keys, sets, {k: Fr(d["weights"][k]) for k in keys}, [Fr(c) for c in d["poly"]]


def sums(f, n):
    for _ in range(n):
        f = np.tensordot(f, B1, axes=(0, 0))                                     # each step moves one copy to the end
    return f


def spanned(f, n):
    c = sums(f, n)
    g = c
    for _ in range(n):
        g = np.tensordot(g, B1, axes=(0, 1))
    return np.array_equal(g, 16 ** n * f), c


def orbit_values(c, n, mats):
    """c^T (O_{a_1} x ... x O_{a_n}) c for all tuples (a_1..a_n), in int64 (bound asserted)."""
    assert int((c * c).sum()) * 9 ** n < 2 ** 62                                 # |entry sum| <= |c|^2 prod |O_a|_op
    O = np.stack(mats)
    r = c.reshape(9, -1)
    X = np.einsum("ip,aij,jq->apq", r, O, r, optimize=True)
    for _ in range(n - 1):
        k, m = X.shape[0], X.shape[1] // 9
        X = X.reshape(k, 9, m, 9, m).transpose(0, 2, 4, 1, 3).reshape(k * m * m, 81) @ O.reshape(len(mats), 81).T
        X = X.reshape(k, m, m, len(mats)).transpose(0, 3, 1, 2).reshape(k * len(mats), m, m)
    return X.reshape((len(mats),) * n)


def combine(weights, keys, T, n, count, use_perms=True):
    """s for each multiset (or, for control K3, for each tuple), as Fractions."""
    out = {}
    D = math.lcm(*(weights[k].denominator for k in keys))
    w = [int(weights[k] * D) for k in keys]
    for a in (itertools.combinations_with_replacement if use_perms else lambda r, k: itertools.product(r, repeat=k))(range(count), n):
        tuples = list(itertools.permutations(a)) if use_perms else [a] * math.factorial(n)
        out[a] = Fr(sum(wj * sum(int(T[k][t]) for t in tuples) for wj, k in zip(w, keys)), D * math.factorial(n))
    return out


def ev(p, x):
    r = Fr(0)
    for c in reversed(p):
        r = r * x + c
    return r


def strip(p):
    while p and p[-1] == 0:
        p = p[:-1]
    return p


def rem(a, b):
    a = list(a)
    while len(a) >= len(b):
        f = a[-1] / b[-1]
        for i in range(len(b)):
            a[len(a) - len(b) + i] -= f * b[i]
        a.pop()
    return strip(a)


def sturm(p, lo, hi):
    """(square-free?, number of distinct roots in (lo, hi])."""
    ch = [strip(p), strip([i * c for i, c in enumerate(p)][1:])]
    while True:
        r = rem(ch[-2], ch[-1])
        if not r:
            break
        ch.append([-c for c in r])

    def var(x):
        s = [v for v in (ev(q, x) for q in ch) if v != 0]
        return sum((u > 0) != (v > 0) for u, v in zip(s, s[1:]))
    return len(ch[-1]) == 1, var(lo) - var(hi)


def main(paths):
    ok_all = True
    mats, kinds, vals = one_copy()
    print("O  one copy: 128 relabellings, 16 fix PR_q ; orbit matrices: %d on compatible pairs, %d on incompatible pairs"
          % (sum(kinds), len(kinds) - sum(kinds)))
    for path in paths:
        t0 = time.time()
        n, keys, sets, y, poly = load(path)
        print("\n== %s : nb, n = %d, %d sets" % (path, n, len(keys)))
        T, good = {}, True
        for k in keys:
            sp, c = spanned(sets[k], n)
            good &= sp
            T[k] = orbit_values(c, n, mats)
        S = good and all(v > 0 for v in y.values()) and sum(y.values()) == 1
        print("S  every set spanned, weights positive with sum 1: %s" % S)

        s = combine(y, keys, T, n, len(mats))
        inc = [a for a in s if not all(kinds[i] for i in a)]
        com = [a for a in s if all(kinds[i] for i in a)]
        bad = sum(s[a] != 0 for a in inc)
        print("I  multisets with an incompatible member: %d ; nonzero sums: %d ; the others: %d" % (len(inc), bad, len(com)))

        # T is the sum over the support, so the average has coefficient s / prod |O|^2 on O, and pairing with K gives s prod v
        p = [Fr(0)] * (n + 1)
        for a in com:
            mult = math.factorial(n) // math.prod(math.factorial(a.count(i)) for i in set(a))
            q = [Fr(1)]
            for i in a:
                c0, c1 = vals[i]
                q = [(q[j] if j < len(q) else 0) * c0 + (q[j - 1] * c1 if j else 0) for j in range(len(q) + 1)]
            for j, cq in enumerate(q):
                p[j] += mult * s[a] * cq / 16 ** (2 * n)
        same = p == poly
        sqf, roots = sturm(p, Fr(-1), Fr(1))
        lo, hi = Fr(-1), Fr(1)
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if ev(p, mid) > 0 else (lo, mid)
        b = Fr(math.ceil(4 * hi * 10 ** 6), 10 ** 6)
        P = same and sqf and roots == 1 and ev(p, Fr(-1)) > 0 and ev(p, b / 4) < 0 < ev(p, (b - Fr(1, 10 ** 6)) / 4)
        print("P  equals the file's polynomial: %s ; square-free: %s ; roots in (-1, 1]: %d ; bound %.6f with exact signs: %s"
              % (same, sqf, roots, float(b), P))

        y1 = dict(y)
        y1[keys[0]] += Fr(1, 1000)
        s1 = combine(y1, keys, T, n, len(mats))
        k1 = sum(s1[a] != 0 for a in inc)
        f2 = sets[keys[0]].copy()
        f2[(0,) * n] ^= 1
        k2 = spanned(f2, n)[0]
        s3 = combine(y, keys, T, n, len(mats), use_perms=False)
        k3 = sum(v != 0 for a, v in s3.items() if not all(kinds[i] for i in a))
        ctl = k1 > 0 and not k2 and k3 > 0
        print("K  controls: K1 nonzero sums %d ; K2 spanned after a flip: %s ; K3 nonzero sums without copy permutations %d ; "
              "fail as they must: %s" % (k1, k2, k3, ctl))
        ok = S and bad == 0 and P and ctl
        ok_all &= ok
        print("=> %s : CHSH <= %.6f (%.0f s)" % ("VERIFIED" if ok else "NOT VERIFIED", float(b), time.time() - t0))
    print("\nALL VERIFIED: %s" % ok_all)
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
