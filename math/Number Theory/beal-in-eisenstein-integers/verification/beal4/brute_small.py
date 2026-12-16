"""Independent brute force for beal_eis.py at a small bound (pure Python sets, no numpy, no hashing tricks).
Different enumeration: all (x, e) by a square box scan with an exact norm test, values in a Python set,
every ordered pair (a, b) tested by set membership of a + b. Coprimality by norm-gcd plus an exact ideal test.
Usage: python -I brute_small.py E0 LOGN   -> prints the primitive solution set as JSON (sorted), for comparison.
"""
import sys, json, math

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

def coprime(x, y):
    # x, y coprime in Z[w] iff the ideal (x, y) is the unit ideal; test: some prime ideal divides both.
    # Every prime ideal dividing x has norm dividing N(x). Brute: gcd of norms 1 -> coprime;
    # else check each prime ideal above each common rational prime by divisibility.
    g = math.gcd(nrm(x), nrm(y))
    if g == 1:
        return True
    p = 2
    primes = []
    n = g
    while p * p <= n:
        if n % p == 0:
            primes.append(p)
            while n % p == 0: n //= p
        p += 1
    if n > 1: primes.append(n)
    for p in primes:
        # candidate prime elements pi with N(pi) = p or p^2 (inert: pi = p)
        cands = [(p, 0)]
        r = int(math.isqrt(4 * p // 3)) + 2
        for b in range(-r, r + 1):
            for a in range(-r - 1, r + 2):
                if nrm((a, b)) == p:
                    cands.append((a, b))
        for pi in cands:
            if divides(pi, x) and divides(pi, y):
                return False
    return True

def divides(pi, x):
    c, d = pi
    num = mul(x, (c - d, -d))
    n = nrm(pi)
    return num[0] % n == 0 and num[1] % n == 0

def main():
    E0, LOGN = int(sys.argv[1]), int(sys.argv[2])
    B = 1 << LOGN
    vals = set()
    for e in range(E0, LOGN + 1):
        R = int(math.isqrt(int(B ** (1.0 / e)) * 4)) + 3
        for a in range(-R, R + 1):
            for b in range(-R, R + 1):
                if (a, b) == (0, 0): continue
                if nrm((a, b)) ** e < B:
                    vals.add(pw((a, b), e))
    vl = sorted(vals)
    prim = set()
    for a in vl:
        for b in vl:
            s = (a[0] + b[0], a[1] + b[1])
            if s in vals and coprime(a, b):
                prim.add((min(a, b), max(a, b), s))
    print(json.dumps({"E0": E0, "LOGN": LOGN, "P": len(vals), "primitive": sorted([list(map(list, t)) for t in prim])}))

if __name__ == "__main__":
    main()
