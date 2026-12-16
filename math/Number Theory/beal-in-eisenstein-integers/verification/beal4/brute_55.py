"""Independent check of beal_55.py at a small bound: no lemma, no S sets, no residue filter.
Every unordered pair {x, y} with 0 < N(x), N(y) < 2^LOGB and x, y coprime (Euclid in Z[w]); W = x^5 + y^5 != 0;
W is kept if it is an m-th power for some 3 <= m < 70 (integer test on N(W), then an exact root by a box scan over
candidates of norm N(W)^(1/m), not the engine's complex-root routine). Prints the sorted primitive pair list as JSON.
Also a property test of the lemma's gcd step on random coprime pairs: gcd(x + y, Q) divides 5.
Usage: python -I brute_55.py LOGB [--all]   (--all: keep non-primitive pairs too, for the --allS comparison)
"""
import sys, json, math, random

def mul(x, y):
    a, b = x; c, d = y
    return (a*c - b*d, a*d + b*c - b*d)

def nrm(x):
    a, b = x
    return a*a - a*b + b*b

def pw(x, e):
    r = (1, 0)
    for _ in range(e):
        r = mul(r, x)
    return r

def ediv(x, y):
    c, d = y; n = nrm(y)
    num = mul(x, (c - d, -d))
    return num, n

def divides(y, x):
    num, n = ediv(x, y)
    return num[0] % n == 0 and num[1] % n == 0

def gcd(x, y):
    while y != (0, 0):
        num, n = ediv(x, y)
        q = ((2*num[0] + n) // (2*n), (2*num[1] + n) // (2*n))
        qy = mul(q, y)
        x, y = y, (x[0] - qy[0], x[1] - qy[1])
    return x

def elements(X):
    R = int(math.isqrt(4 * X)) + 2
    return [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if (a, b) != (0, 0) and nrm((a, b)) < X]

ROOTCACHE = {}
def is_mth_power(W, m):
    n = nrm(W)
    r = round(n ** (1.0 / m))
    nr = next((t for t in (r - 1, r, r + 1) if t >= 1 and t**m == n), None)
    if nr is None:
        return False
    if nr not in ROOTCACHE:
        R = int(math.isqrt(4 * nr)) + 2
        ROOTCACHE[nr] = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if nrm((a, b)) == nr]
    return any(pw(z, m) == W for z in ROOTCACHE[nr])

def main():
    LOGB = int(sys.argv[1])
    E = elements(1 << LOGB)
    prim = []
    for i, x in enumerate(E):
        for y in E[i:]:
            if "--all" not in sys.argv and nrm(gcd(x, y)) != 1:
                continue
            x5, y5 = pw(x, 5), pw(y, 5)
            W = (x5[0] + y5[0], x5[1] + y5[1])
            if W == (0, 0):
                continue
            if any(is_mth_power(W, m) for m in range(3, 70)):
                prim.append([min(x, y), max(x, y)])  # with --all: every pair, coprime or not
    # lemma property test
    random.seed(1215)
    bad = 0
    for _ in range(20000):
        x = (random.randint(-999, 999), random.randint(-999, 999))
        y = (random.randint(-999, 999), random.randint(-999, 999))
        if x == (0, 0) or y == (0, 0) or nrm(gcd(x, y)) != 1:
            continue
        s = (x[0] + y[0], x[1] + y[1])
        if s == (0, 0):
            continue
        x5, y5 = pw(x, 5), pw(y, 5)
        tot = (x5[0] + y5[0], x5[1] + y5[1])
        num, n = ediv(tot, s)
        Q = (num[0] // n, num[1] // n)
        assert mul(Q, s) == tot
        g = gcd(s, Q)
        if not divides(g, (5, 0)):
            bad += 1
    print(json.dumps({"LOGB": LOGB, "elements": len(E), "primitive_pairs": sorted(prim), "lemma_violations": bad}))

if __name__ == "__main__":
    main()
