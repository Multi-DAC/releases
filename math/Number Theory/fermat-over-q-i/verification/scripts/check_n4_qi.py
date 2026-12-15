"""n = 4 over Q(i) via E2: Y^2 = X^3 + 4X (rank 0 over Q(i): 32.a4 has rank 0 and its (-1)-twist is itself).
Bound the torsion of E2(Q(i)) by reduction at split primes q = 1 mod 4 (good reduction away from 2; e = 1 < q - 1),
list the torsion points over Q(i) found by search, and test each against the Fermat map of Prop. 3.2:
t = Y/(2X), s = t^2 - 2/X must satisfy s^2 = t^4 - 1 with s, t nonzero for a solution with xyz != 0.
"""
import sympy as sp
I = sp.I

def count(a, b, q):
    c = 1
    for X0 in range(q):
        for Y0 in range(q):
            if (Y0 * Y0 - (X0**3 + a * X0 + b)) % q == 0:
                c += 1
    return c

for q in (5, 13, 17, 29, 37):
    print("q =", q, "#E2(F_q) =", count(4, 0, q))
# candidate torsion points over Q(i): search small Gaussian x with x^3 + 4x a square in Z[i]
pts = []
R = range(-6, 7)
for a in R:
    for b in R:
        x = a + b * I
        rhs = sp.expand(x**3 + 4 * x)
        for c in range(-40, 41):
            for d in range(-40, 41):
                y = c + d * I
                if sp.expand(y**2 - rhs) == 0:
                    pts.append((x, y))
print("affine points found (|re|,|im| <= 6):", len(pts), pts)
for X, Y in pts:
    if X == 0:
        print((X, Y), "X = 0: not from the map (X = 2/(t^2 - s) is never 0)")
        continue
    t = sp.simplify(Y / (2 * X)); s = sp.simplify(t**2 - 2 / X)
    ok = sp.simplify(s**2 - (t**4 - 1)) == 0
    print((X, Y), "t =", t, "s =", s, "on s^2 = t^4 - 1:", ok, "| s*t != 0:", (s != 0 and t != 0))
