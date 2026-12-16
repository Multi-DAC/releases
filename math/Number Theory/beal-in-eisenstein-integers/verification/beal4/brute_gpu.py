"""Independent check of gpu_pairs.py at a small bound: sets by a square box scan into Python sets, every pair,
membership of t in S_e = { x^e : N(x)^e < 2^(LOGN+2) } (no residues, no roots). Prints sorted hits as JSON
[combo, e, a, b] for comparison with all_hits.  Usage: python -I brute_gpu.py MODE LOGN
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

mode, LOGN = sys.argv[1], int(sys.argv[2])
B = 1 << LOGN
if mode == '45':
    A = sorted(powers(6, LOGN + 1, B)); Bs = sorted(powers(5, 5, B)); combos = [(1, 1), (-1, 1)]; exps = [4]
else:
    A = sorted(powers(6, 6, B)); Bs = sorted(powers(6, LOGN + 1, B)); combos = [(1, 1), (-1, 1), (1, -1)]; exps = [4, 5, 6]
S = {e: powers(e, e, 1 << (LOGN + 2)) for e in exps}
hits = []
for sa, sb in combos:
    for a in A:
        for b in Bs:
            t = (sa*a[0] + sb*b[0], sa*a[1] + sb*b[1])
            for e in exps:
                if t != (0, 0) and t in S[e]:
                    hits.append([[sa, sb], e, list(a), list(b)])
print(json.dumps({"mode": mode, "LOGN": LOGN, "A": len(A), "B": len(Bs), "hits": sorted(hits)}))
