"""Independent check of beal_44p.py --k1 at a small bound: every unordered pair {x, y} (coprime or not) with
0 < N(x)^4, N(y)^4 < 2^LOGN; W = x^4 + y^4 != 0 kept if it is an m-th power for some m in the class list
{5,6,7,9,11,...,67} (box scan over all elements of the root norm). Prints sorted pairs as JSON.
Usage: python -I brute_44p.py LOGN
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

CLASSES = [5, 6, 7, 9] + [p for p in range(11, 68) if all(p % d for d in range(2, p))]
CACHE = {}
def is_mth(W, m):
    n = nrm(W); r = round(n ** (1.0 / m))
    nr = next((t for t in (r - 1, r, r + 1) if t >= 1 and t**m == n), None)
    if nr is None: return False
    if nr not in CACHE:
        R = int(math.isqrt(4 * nr)) + 2
        CACHE[nr] = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if nrm((a, b)) == nr]
    return any(pw(z, m) == W for z in CACHE[nr])

LOGN = int(sys.argv[1]); B = 1 << LOGN
R = 3 + int(B ** (1.0 / 8) * 1.3)
E = sorted((a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if (a, b) != (0, 0) and nrm((a, b))**4 < B)
out = []
for i, x in enumerate(E):
    for y in E[i:]:
        W = tuple(u + v for u, v in zip(pw(x, 4), pw(y, 4)))
        if W != (0, 0) and any(is_mth(W, m) for m in CLASSES):
            out.append([list(x), list(y)])
print(json.dumps({"LOGN": LOGN, "elements": len(E), "pairs": out}))
