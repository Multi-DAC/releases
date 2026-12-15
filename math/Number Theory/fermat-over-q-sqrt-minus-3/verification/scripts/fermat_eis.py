"""Fermat's equation x^p + y^p = z^p over Z[w] (w^2 + w + 1 = 0), p prime, 5 <= p <= 67, inside the bound of the
Beal paper's Theorem 1.3 (every primitive sum of 4-full Eisenstein integers has M < 2^55, M the largest complex
modulus). Written 2026-12-15 (Beal night, breath 2). Run: python -I fermat_eis.py [pmin pmax] [--brute]

Method (the S-set lemma). Let x, y, z in Z[w] be pairwise coprime with x^p + y^p = z^p, p >= 5 prime.
x^p + y^p = (x + y) * Phi, Phi = sum_i (-1)^i x^(p-1-i) y^i, and Phi = p x^(p-1) mod (x + y), so any prime dividing
both x + y and Phi divides p (it cannot divide x, being coprime to y). So for a prime q not above p, v_q(x + y) =
v_q(z^p) is a multiple of p. Hence x + y = unit * prod_{pi | p} pi^a_pi * c^p, with any a_pi >= 0 (no LTE used:
exponents at p are left free). Since |x|, |y| < R = 2^(55/p), |x + y| < 2R. The triples (z, -x, y) and (z, -y, x)
satisfy the same hypotheses, so z - x and z - y lie in the same set S. Given s1 = x + y, s2 = z - x, s3 = z - y:
z = (s1 + s2 + s3) / 2, x = z - s2, y = z - s3. So every solution is found by running over S^3.

Independent check (--brute): for p >= 11, all pairs (x, y) with |x|, |y| < R, testing whether x^p + y^p is a p-th
power of some z with |z| < R by table lookup. No use of the lemma.

Elements are pairs (a, b) meaning a + b*w. Exact integer arithmetic throughout.
"""
import itertools
import math
import sys

# Bound on N = max N(x^p), N(y^p), N(z^p). Default: the paper's Theorem 1.3, M < 2^55, i.e. N < 2^110 (strict).
# --logn L (added 2026-12-15 breath 5) switches to the Lean height bound of FermatEisSkeleton `Diff.bound`: N <= 2^L
# (non-strict), L = 186. The S-set filter below is a superset filter, so it uses <= in both modes.
LOGN = 110
STRICT = True

UNITS = [(1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)]  # +-1, +-w, +-w^2 = -+(1 + w)


def mul(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def norm(x):
    a, b = x
    return a * a - a * b + b * b


def power(x, n):
    r = (1, 0)
    for _ in range(n):
        r = mul(r, x)
    return r


def elements(nmax):
    """All nonzero a + b w with norm < nmax."""
    B = math.isqrt(4 * nmax // 3 + 4) + 1
    out = []
    for a in range(-B, B + 1):
        for b in range(-B, B + 1):
            n = a * a - a * b + b * b
            if 0 < n < nmax:
                out.append((a, b))
    return out


def primes_above(p):
    """Generators of the primes of Z[w] above the rational prime p >= 5 (unramified)."""
    if p % 3 == 2:
        return [(p, 0)]  # inert
    for a, b in elements(p + 1):
        if norm((a, b)) == p:
            pi = (a, b)
            conj = (a - b, -b)  # conjugate of a + b w is (a - b) - b w
            return [pi, conj]
    raise ValueError(p)


def in_bound(x, p):
    """N(x)^p < 2^LOGN (paper mode, |x|^p < 2^55) or N(x)^p <= 2^LOGN (Lean mode)."""
    v = norm(x) ** p
    return v < 2 ** LOGN if STRICT else v <= 2 ** LOGN


def build_S(p):
    lim = 2 ** (2 * p + LOGN)  # |s| <= 2R  <=>  N(s)^p <= lim (superset filter, <= in both modes)
    pis = primes_above(p)
    # all products prod pi^a with N(P)^p < lim
    prods = [((1, 0), 1)]
    for pi in pis:
        new = []
        for P, NP in prods:
            Q, NQ = P, NP
            while NQ ** p <= lim:
                new.append((Q, NQ))
                Q, NQ = mul(Q, pi), NQ * norm(pi)
        prods = new
    # s = u * P * c^p has N(s) = N(P) * N(c)^p, and we need N(s)^p < lim, i.e. N(s) < 2^((2p+110)/p).
    # So N(c)^p < 2^((2p+110)/p): enumerate N(c) < 2^((2p+110)/p^2) + 2, then filter exactly.
    # (Bug fixed 01:34: the first version bounded N(c) instead of N(c)^p and enumerated ~2^24 elements at p=5.)
    nmax = int(2 ** ((2 * p + LOGN) / (p * p))) + 2
    cs = elements(nmax)
    cp = {c: power(c, p) for c in cs}
    S = set()
    for P, NP in prods:
        for c in cs:
            if (NP * norm(c) ** p) ** p > lim:
                continue
            base = mul(P, cp[c])
            for u in UNITS:
                S.add(mul(u, base))
    return sorted(S)


def search_S(p, S):
    sols = set()
    Sl = list(S)
    for s1 in Sl:
        for s2 in Sl:
            t = add(s1, s2)
            for s3 in Sl:
                a, b = t[0] + s3[0], t[1] + s3[1]
                if a & 1 or b & 1:
                    continue
                z = (a >> 1, b >> 1)
                x = sub(z, s2)
                y = sub(z, s3)
                if x == (0, 0) or y == (0, 0) or z == (0, 0):
                    continue
                if not (in_bound(x, p) and in_bound(y, p) and in_bound(z, p)):
                    continue
                if add(power(x, p), power(y, p)) == power(z, p):
                    sols.add((x, y, z))
    return sols


def search_brute(p):
    nmax = int(2 ** (LOGN / p)) + 2
    if nmax > 5000:  # guard (01:45): brute is for p >= 11 only; p = 5, 7 would need ~1e7 / ~2e5 elements
        sys.exit("brute refused at p=%d (norm bound %d)" % (p, nmax))
    els = [e for e in elements(nmax) if in_bound(e, p)]
    pw = {e: power(e, p) for e in els}
    inv = {}
    for e, v in pw.items():
        inv.setdefault(v, []).append(e)
    sols = set()
    for x in els:
        px = pw[x]
        for y in els:
            v = add(px, pw[y])
            if v in inv:
                for z in inv[v]:
                    sols.add((x, y, z))
    return sols, len(els)


def gcd(x, y):
    """Euclid in Z[w] (norm-Euclidean), via exact rounding of x / y."""
    while y != (0, 0):
        n = norm(y)
        # x * conj(y) / N(y), rounded coordinatewise to the nearest lattice point candidate
        cy = (y[0] - y[1], -y[1])
        num = mul(x, cy)
        best = None
        for da in (0, 1):
            for db in (0, 1):
                q = (num[0] // n + da, num[1] // n + db)
                r = sub(x, mul(q, y))
                if best is None or norm(r) < norm(best[1]):
                    best = (q, r)
        x, y = y, best[1]
    return x


def classify(sols):
    unit_only = all(norm(v) == 1 for s in sols for v in s)
    coprime = all(norm(gcd(s[0], s[1])) == 1 and norm(gcd(s[0], s[2])) == 1 and norm(gcd(s[1], s[2])) == 1
                  for s in sols)
    return unit_only, coprime


def main():
    global LOGN, STRICT
    argv = sys.argv[1:]
    if "--logn" in argv:
        i = argv.index("--logn")
        LOGN, STRICT = int(argv[i + 1]), False
        del argv[i:i + 2]
    sys.argv = [sys.argv[0]] + argv
    print("bound: N^p %s 2^%d" % ("<" if STRICT else "<=", LOGN), flush=True)
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    brute = "--brute" in sys.argv
    pmin, pmax = (int(args[0]), int(args[1])) if args else (5, 67)
    ps = [p for p in range(pmin, pmax + 1) if p >= 5 and all(p % d for d in range(2, p))]
    for p in ps:
        S = build_S(p)
        if len(S) > 3000:
            sys.exit("p=%d: |S|=%d is over the 3000 guard; refusing the S^3 loop" % (p, len(S)))
        allsols = search_S(p, S)
        prim = {s for s in allsols if primitive(s)}
        line = "p=%d |S|=%d hits=%d primitive=%d primitive_all_units=%s" % (
            p, len(S), len(allsols), len(prim), all(norm(v) == 1 for s in prim for v in s))
        # mutant: without the units in S, the unit solutions must disappear (x + y is a unit for them)
        Sm = [s for s in S if norm(s) != 1]
        line += " | mutant(no units in S): primitive=%d" % len({s for s in search_S(p, Sm) if primitive(s)})
        if brute:
            bs, ne = search_brute(p)
            bprim = {s for s in bs if primitive(s)}
            line += " | brute: %d elements, %d hits, primitive=%d, same_primitive_set=%s" % (
                ne, len(bs), len(bprim), bprim == prim)
        print(line, flush=True)
        for s in sorted(prim):
            if any(norm(v) != 1 for v in s):
                print("   PRIMITIVE NON-UNIT:", s, flush=True)


def primitive(s):
    x, y, z = s
    return norm(gcd(x, y)) == 1 and norm(gcd(x, z)) == 1 and norm(gcd(y, z)) == 1


if __name__ == "__main__":
    main()
