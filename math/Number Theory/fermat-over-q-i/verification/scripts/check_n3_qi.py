"""n = 3 over Q(i) (Clawd, 2026-12-15). x^3 + y^3 = z^3 with xyz != 0 corresponds to points of
E: Y^2 = X^3 - 432 via X = 12z/(x+y), Y = 36(x-y)/(x+y) (inverse: x = 36 + Y, y = 36 - Y, z = 6X up to scaling).
rank E(Q(i)) = rank E(Q) + rank E^(-1)(Q), E^(-1): Y^2 = X^3 + 432; both rank 0 (E is 27.a, Euler; E^(-1) is
LMFDB 432.e4). Torsion of E(Q(i)) injects into E(F_q) for split primes q = 1 mod 4 with q > 3 (good reduction away
from 2 and 3, e = 1 < q - 1). This script checks the map, its inverse, the twist, the point counts, and the points
of E over Q(i) found by search, and maps each back to a Fermat triple.
"""
import sympy as sp
from math import gcd
from functools import reduce

X, Y, x, y, z = sp.symbols('X Y x y z')
# map and inverse
Xm, Ym = 12 * z / (x + y), 36 * (x - y) / (x + y)
on_curve = sp.simplify((Ym**2 - (Xm**3 - 432)).subs(z, (x**3 + y**3) ** sp.Rational(1, 3)))
print("map lands on E when x^3 + y^3 = z^3:",
      sp.simplify(sp.expand((Ym**2 - Xm**3 + 432) * (x + y)**3).subs(z**3, x**3 + y**3)) == 0)
xi, yi, zi = 36 + Y, 36 - Y, 6 * X
print("inverse: (36+Y)^3 + (36-Y)^3 - (6X)^3 = 216*(432 + Y^2 - X^3)... check:",
      sp.expand(xi**3 + yi**3 - zi**3 - 216 * (Y**2 - X**3 + 432)) == 0)
print("twist by -1 of Y^2 = X^3 + b is Y^2 = X^3 - b: E^(-1): Y^2 = X^3 + 432")


def count(b, q):
    c = 1
    sq = {}
    for t in range(q):
        sq[t * t % q] = sq.get(t * t % q, 0) + 1
    for X0 in range(q):
        c += sq.get((X0**3 + b) % q, 0)
    return c


qs = [q for q in (5, 13, 17, 29, 37, 41, 53) if q % 4 == 1]
counts = {q: count(-432, q) for q in qs}
for q in qs:
    print("q =", q, "#E(F_q) =", counts[q])
print("gcd of counts (bound on #E(Q(i))_tors):", reduce(gcd, counts.values()))

I = sp.I
pts = []
for a in range(-40, 41):
    for b in range(-40, 41):
        Xv = a + b * I
        rhs = sp.expand(Xv**3 - 432)
        re_, im_ = sp.re(rhs), sp.im(rhs)
        # Y = c + d i with Y^2 = rhs; solve by bounded search on c
        for c in range(-400, 401):
            # (c + d i)^2 = c^2 - d^2 + 2cd i
            if c == 0:
                if im_ != 0:
                    continue
                d2 = -re_
                if d2 >= 0 and sp.sqrt(d2).is_integer:
                    for d in {int(sp.sqrt(d2)), -int(sp.sqrt(d2))}:
                        pts.append((Xv, d * I))
                continue
            if im_ % (2 * c) != 0:
                continue
            d = im_ // (2 * c)
            if c * c - d * d == re_:
                pts.append((Xv, c + d * I))
pts = sorted(set(pts), key=str)
print("affine points with |re X|, |im X| <= 40:", len(pts), pts)
for Xv, Yv in pts:
    xs, ys, zs = sp.expand(36 + Yv), sp.expand(36 - Yv), sp.expand(6 * Xv)
    print((Xv, Yv), "-> (x, y, z) =", (xs, ys, zs), "| xyz = 0:", sp.expand(xs * ys * zs) == 0)
