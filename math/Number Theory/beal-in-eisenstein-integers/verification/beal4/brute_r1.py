"""Independent check of beal_one_small.py at a small bound: no residue filter, no complex roots.
P7 = { x^e : e >= 7, N(x)^e < 2^LOGN } and S_e = { x^e : N(x)^e < 2^(LOGN+2) } for e = 4, 5, 6, built by a square
box scan with exact norms into Python sets. Every unordered pair gives u + v, every ordered pair u - v (u != v);
a hit is membership in S_e. Prints the sorted hit list [op, e, u, v] as JSON for comparison with all_hits.
Usage: python -I brute_r1.py LOGN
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

def powers(elo, ehi, B):
    s = set()
    for e in range(elo, ehi + 1):
        R = int(math.isqrt(int(B ** (1.0 / e)) * 4)) + 3
        for a in range(-R, R + 1):
            for b in range(-R, R + 1):
                if (a, b) != (0, 0) and nrm((a, b)) ** e < B:
                    s.add(pw((a, b), e))
    return s

def main():
    LOGN = int(sys.argv[1])
    P = sorted(powers(7, LOGN + 1, 1 << LOGN))
    S = {e: powers(e, e, 1 << (LOGN + 2)) for e in (4, 5, 6)}
    hits = []
    for i, u in enumerate(P):
        for j, v in enumerate(P):
            s = (u[0] + v[0], u[1] + v[1]); d = (u[0] - v[0], u[1] - v[1])
            for e in (4, 5, 6):
                if j >= i and s in S[e]:
                    hits.append(['+', e, list(u), list(v)])
                if j != i and d in S[e]:
                    hits.append(['-', e, list(u), list(v)])
    print(json.dumps({"LOGN": LOGN, "P": len(P), "hits": sorted(hits)}))

if __name__ == "__main__":
    main()
