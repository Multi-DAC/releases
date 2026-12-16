"""Independent CPU brute force for control (d), 2026-12-15, lane uncond7. Shares NO code with core7.py / search7.py.

P_box = {6 units} u {a^k : a non-unit, every k with 7 <= k and 3^k <= 2^LOGN (no exponent reduction, no k cap below that),
         N(a)^k <= 2^LOGN}. Elements c + d w are stored as integer pairs; multiplication uses the regular representation
(multiplication by a + b w on the basis (1, w) is the matrix [[a, -b], [b, a - b]]), powers by k-fold repeated
multiplication. Then every ordered pair (X, Y) in P_box^2 is tested by exact set membership of X + Y. No hashing, no
symmetry reduction. Writes brute_N{LOGN}.json: |P_box|, the sorted P list, and the sorted ordered solution set.
Usage: python -I brute7.py LOGN
"""
import sys, json, time


def mul(x, y):
    a, b = x
    c, d = y
    # [[a, -b], [b, a - b]] @ (c, d)
    return (a * c - b * d, b * c + (a - b) * d)


def norm(x):
    c, d = x
    return c * c - c * d + d * d


def main():
    L = int(sys.argv[1])
    B = 2 ** L
    t0 = time.time()
    units = set()
    for c in range(-1, 2):
        for d in range(-1, 2):
            if norm((c, d)) == 1:
                units.add((c, d))
    assert len(units) == 6
    P = set(units)
    k = 7
    while 3 ** k <= B:
        # all non-units a with N(a)^k <= B; N(c + d w) >= 3 d^2 / 4, so |d| <= sqrt(4 X / 3); similarly |c|
        X = 1
        while (X + 1) ** k <= B:
            X += 1
        r = 1
        while 3 * r * r <= 4 * X:
            r += 1
        for c in range(-r - 1, r + 2):
            for d in range(-r - 1, r + 2):
                n = norm((c, d))
                if n >= 2 and n <= X:
                    v = (1, 0)
                    for _ in range(k):
                        v = mul(v, (c, d))
                    assert norm(v) == n ** k
                    P.add(v)
        k += 1
    kmax = k - 1
    Pl = sorted(P)
    sols = []
    for x in Pl:
        for y in Pl:
            z = (x[0] + y[0], x[1] + y[1])
            if z in P:
                sols.append([list(x), list(y), list(z)])
    sols.sort()
    print(f"brute LOGN={L}: exponents 7..{kmax}, |P| = {len(P)}, ordered pairs {len(P)**2}, ordered solutions {len(sols)}, "
          f"{time.time()-t0:.1f}s")
    json.dump({"logn": L, "kmax": kmax, "P": len(P), "Plist": [list(v) for v in Pl], "solutions": sols},
              open(f"brute_N{L}.json", "w"))


if __name__ == "__main__":
    main()
