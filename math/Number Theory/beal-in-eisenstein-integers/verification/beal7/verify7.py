"""Second, independent exact check of every hit in a search7 result JSON (2026-12-15, lane uncond7). Shares no code
with core7.py / search7.py. For each hit (X, Y, Z):
  - every listed representation (base, m) of X, Y, Z is recomputed: m = 0 means a unit (norm 1, value = base); otherwise
    7 <= m <= 92, base a non-unit (norm >= 2), N(base)^m <= 2^LOGN, base^m by m-fold repeated multiplication == value;
  - X + Y == Z exactly;
  - coprimality: gcd(X, Y) in Z[w] by a Euclid written here with Fraction rounding; primitive iff the gcd has norm 1;
  - all-unit iff N(X) = N(Y) = N(Z) = 1.
Usage: python -I verify7.py RESULT_JSON"""
import sys, json
from fractions import Fraction


def mul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, b * c + (a - b) * d)


def nrm(x):
    return x[0] * x[0] - x[0] * x[1] + x[1] * x[1]


def pw(x, k):
    v = (1, 0)
    for _ in range(k):
        v = mul(v, x)
    return v


def rnd(f):
    return (f.numerator * 2 + f.denominator) // (2 * f.denominator)


def gcd(x, y):
    while y != (0, 0):
        n = nrm(y)
        cy = (y[0] - y[1], -y[1])                 # conj(y)
        t = mul(x, cy)                            # x / y = t / n
        q = (rnd(Fraction(t[0], n)), rnd(Fraction(t[1], n)))
        qy = mul(q, y)
        r = (x[0] - qy[0], x[1] - qy[1])
        assert nrm(r) < n
        x, y = y, r
    return x


def check_rep(v, reps, LOGN):
    assert reps, "no representation"
    for base, m in reps:
        base = tuple(base)
        if m == 0:
            assert nrm(base) == 1 and base == v, ("unit rep", v, base)
        else:
            n = nrm(base)
            assert 7 <= m <= 92 and n >= 2 and n ** m <= 2 ** LOGN, ("bounds", v, base, m)
            assert pw(base, m) == v, ("power", v, base, m)


def main():
    R = json.load(open(sys.argv[1]))
    LOGN = R["logn"]
    hits = R["hits"]
    assert len(hits) == R["exact_hits"], ("hit list truncated", len(hits), R["exact_hits"])
    nprim = nunit = 0
    bad = []
    for h in hits:
        X, Y, Z = tuple(h["X"]), tuple(h["Y"]), tuple(h["Z"])
        check_rep(X, h["repX"], LOGN); check_rep(Y, h["repY"], LOGN); check_rep(Z, h["repZ"], LOGN)
        assert (X[0] + Y[0], X[1] + Y[1]) == Z
        prim = nrm(gcd(X, Y)) == 1
        allu = nrm(X) == 1 and nrm(Y) == 1 and nrm(Z) == 1
        assert prim == h["primitive"] and allu == h["all_unit"], ("classification differs", h)
        nprim += prim
        nunit += prim and allu
        if prim and not allu:
            bad.append(h)
    print(f"verify7: {len(hits)} hits re-checked exactly (reps, bounds, X + Y = Z, gcd); primitive {nprim}, "
          f"primitive all-unit {nunit}, PRIMITIVE NON-UNIT {len(bad)}; search7 classification agrees on every hit")
    for h in bad:
        print("  PRIMITIVE NON-UNIT (verified twice):", h)
    # the unit relations reported by the kernel, re-derived by brute force over the 36 unit pairs
    U = [(c, d) for c in (-1, 0, 1) for d in (-1, 0, 1) if nrm((c, d)) == 1]
    brute = sorted([list(u), list(v), [u[0] + v[0], u[1] + v[1]]] for u in U for v in U if nrm((u[0] + v[0], u[1] + v[1])) == 1)
    print(f"unit relations: brute over 36 pairs {len(brute)}, search7 kernel list {len(R['unit_relations_found'])}, "
          f"{'EQUAL' if sorted(R['unit_relations_found']) == brute else 'DIFFERENT'}")


if __name__ == "__main__":
    main()
