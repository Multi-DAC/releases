"""Compare beal_44p.py --k1 hits (filtered to the brute's region and class list) with brute_44p.py, pairs normalised
to {min(x, -x), min(y, -y)} unordered (x^4 depends on x up to sign).  Usage: python -I cmp_44p.py LOGN"""
import sys, json, math
LOGN = int(sys.argv[1])
def nrm(x): return x[0]*x[0] - x[0]*x[1] + x[1]*x[1]
def mul(x, y): return (x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0] - x[1]*y[1])
def pw(x, e):
    r = (1, 0)
    for _ in range(e): r = mul(r, x)
    return r
CLASSES = [5, 6, 7, 9] + [p for p in range(11, 68) if all(p % d for d in range(2, p))]
def is_mth(W, m):
    n = nrm(W); r = round(n ** (1.0 / m))
    nr = next((t for t in (r - 1, r, r + 1) if t >= 1 and t**m == n), None)
    if nr is None: return False
    R = int(math.isqrt(4 * nr)) + 2
    return any(pw((a, b), m) == W for a in range(-R, R + 1) for b in range(-R, R + 1) if nrm((a, b)) == nr)
canon = lambda x: min(tuple(x), (-x[0], -x[1]))
key = lambda p: tuple(sorted([canon(p[0]), canon(p[1])]))
e = json.load(open(f'result_44p_N{LOGN}_k1.json')); b = json.load(open(f'brute_44p_N{LOGN}.json'))
E = set()
for x, y in e['pairs']:
    if nrm(x)**4 < 2**LOGN and nrm(y)**4 < 2**LOGN:
        W = tuple(u + v for u, v in zip(pw(tuple(x), 4), pw(tuple(y), 4)))
        if W != (0, 0) and any(is_mth(W, m) for m in CLASSES):
            E.add(key((x, y)))
Bs = {key(p) for p in b['pairs']}
print(f"LOGN {LOGN}: engine k1 raw pairs {len(e['pairs'])}, in region+classes {len(E)}; brute {len(Bs)} (from {len(b['pairs'])} signed); equal {E == Bs}; brute-only {sorted(Bs - E)[:4]}; engine-only {sorted(E - Bs)[:4]}")
