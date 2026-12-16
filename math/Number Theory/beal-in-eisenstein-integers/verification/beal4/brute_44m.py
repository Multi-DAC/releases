"""Independent check of beal_44m.py at a small bound: every ordered pair (x, y), 0 < N(x)^4, N(y)^4 < 2^LOGB4,
W = y^4 - x^4 != 0, kept if W is an m-th power for some 4 <= m < 70 (integer test on N(W), then a box scan over all
elements of the root norm, not the engine's complex-root routine). Coprime or not (compare with --allS).
Also a property test of the lemma: for random coprime x, y, gcd(y - x, y + x) and gcd(y + x, y^2 + x^2) divide 2.
Usage: python -I brute_44m.py LOGB4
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

def gcd(x, y):
    while y != (0, 0):
        c, d = y; n = nrm(y)
        num = mul(x, (c - d, -d))
        q = ((2*num[0] + n) // (2*n), (2*num[1] + n) // (2*n))
        qy = mul(q, y)
        x, y = y, (x[0] - qy[0], x[1] - qy[1])
    return x

def divides(y, x):
    c, d = y; n = nrm(y)
    num = mul(x, (c - d, -d))
    return num[0] % n == 0 and num[1] % n == 0

CACHE = {}
def is_mth_power(W, m):
    n = nrm(W)
    r = round(n ** (1.0 / m))
    nr = next((t for t in (r - 1, r, r + 1) if t >= 1 and t**m == n), None)
    if nr is None:
        return False
    if nr not in CACHE:
        R = int(math.isqrt(4 * nr)) + 2
        CACHE[nr] = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if nrm((a, b)) == nr]
    return any(pw(z, m) == W for z in CACHE[nr])

def main():
    LOGB4 = int(sys.argv[1])
    B = 1 << LOGB4
    R = 2 + int(B ** (1.0 / 8) * 1.2)
    E = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if (a, b) != (0, 0) and nrm((a, b))**4 < B]
    hits = []
    for x in E:
        for y in E:
            y4, x4 = pw(y, 4), pw(x, 4)
            W = (y4[0] - x4[0], y4[1] - x4[1])
            if W != (0, 0) and any(is_mth_power(W, m) for m in range(4, 70)):
                hits.append([list(x), list(y)])
    random.seed(1215)
    bad = 0
    for _ in range(20000):
        x = (random.randint(-999, 999), random.randint(-999, 999))
        y = (random.randint(-999, 999), random.randint(-999, 999))
        if (0, 0) in (x, y) or nrm(gcd(x, y)) != 1: continue
        d, s = (y[0] - x[0], y[1] - x[1]), (y[0] + x[0], y[1] + x[1])
        x2, y2 = pw(x, 2), pw(y, 2)
        q = (x2[0] + y2[0], x2[1] + y2[1])
        if (0, 0) in (d, s, q): continue
        for g in (gcd(d, s), gcd(s, q), gcd(d, q)):
            if not divides(g, (2, 0)): bad += 1
    print(json.dumps({"LOGB4": LOGB4, "elements": len(E), "all_pairs": sorted(hits), "lemma_violations": bad}))

main()
