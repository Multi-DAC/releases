"""Clawd's independent full-scale check of one solution class (2026-12-15): every X in P with 2X in P gives the
solution X + X = 2X, which is not in the excluded family X + zX (z = w, w^2). My own enumeration of P (every exponent
7..92, no exponent reduction, my own multiplication), at N <= 2^147, must match exactly the hits of the lane's GPU run
with X == Y (up to conjugation). Args: path to run json, LOGN (147)."""
import json, sys, math, time

LOGN = int(sys.argv[2])
BOUND = 1 << LOGN
t0 = time.time()

def mul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)   # w^2 = -1 - w

def power(x, k):
    r = (1, 0)
    while k:
        if k & 1:
            r = mul(r, x)
        x = mul(x, x); k >>= 1
    return r

def iroot_floor(n, k):
    """Largest X with X^k <= n."""
    x = int(round(n ** (1.0 / k))) + 2
    while x ** k > n:
        x -= 1
    while (x + 1) ** k <= n:
        x += 1
    return x

def bases(X, even_only=False):
    """All (a, b) != 0 with a^2 - a b + b^2 <= X and norm >= 3 (non-units)."""
    bmax = math.isqrt(4 * X // 3) + 1
    step = 2 if even_only else 1
    for b in range(-bmax - (bmax % 2 if even_only else 0), bmax + 1, step):
        disc = 4 * X - 3 * b * b
        if disc < 0:
            continue
        r = math.isqrt(disc)
        lo, hi = (b - r) // 2 - 1, (b + r) // 2 + 1
        if even_only:
            lo -= lo % 2
        for a in range(lo, hi + 1, step):
            n = a * a - a * b + b * b
            if 3 <= n <= X:
                yield (a, b)

KMAX = max(k for k in range(7, 200) if 3 ** k <= BOUND)
print("KMAX", KMAX, flush=True)

# pass 1: halves of the even values of P (a^k is divisible by the inert prime 2 iff a is)
halves = set()
for k in range(7, KMAX + 1):
    X = iroot_floor(BOUND, k)
    for a in bases(X, even_only=True):
        v = power(a, k)
        assert v[0] % 2 == 0 and v[1] % 2 == 0
        halves.add((v[0] // 2, v[1] // 2))
print("pass 1: distinct halves of even P values", len(halves), "%.0fs" % (time.time() - t0), flush=True)

# pass 2: every value of P; keep those whose double is in P
D = set()
nP = set() if LOGN <= 60 else None
for k in range(7, KMAX + 1):
    X = iroot_floor(BOUND, k)
    for a in bases(X):
        v = power(a, k)
        if v in halves:
            D.add(v)
        if nP is not None:
            nP.add(v)
print("pass 2: |D| =", len(D), "%.0fs" % (time.time() - t0), flush=True)

# canonical under conjugation (A, B) -> (A - B, -B): keep B >= 0
Dc = {v for v in D if v[1] >= 0}
print("D up to conjugation:", len(Dc), flush=True)

run = json.load(open(sys.argv[1]))
diag = set()
for h in run["hits"]:
    if h["X"] == h["Y"]:
        X = tuple(h["X"])
        diag.add(X if X[1] >= 0 else (X[0] - X[1], -X[1]))
print("run hits with X == Y (canonical):", len(diag))
only_mine = Dc - diag
only_run = diag - Dc
print("only in my enumeration:", len(only_mine), sorted(only_mine)[:5])
print("only in the run:", len(only_run), sorted(only_run)[:5])
print("max norm in D: 2^%.3f" % max(math.log2(4 * (v[0] ** 2 - v[0] * v[1] + v[1] ** 2)) for v in D) if D else "D empty")
print("EQUAL" if not only_mine and not only_run else "DIFFERENT", "total %.0fs" % (time.time() - t0))

# Off-diagonal class: (2X) + (-X) = X, needing 2X, -X and X in P. The pair {2X, -X} has two different members, so it
# exercises the kernel's i != j path. Membership of -X: -X = (-a)^k for odd k; for even k it needs its own test, so
# collect all of P's values that are negatives of D members in pass 3.
negD = {(-v[0], -v[1]) for v in D}
inP_neg = set()
for k in range(7, KMAX + 1):
    X = iroot_floor(BOUND, k)
    for a in bases(X):
        v = power(a, k)
        if v in negD:
            inP_neg.add((-v[0], -v[1]))
E = D & inP_neg   # X with X, 2X, -X all in P
def conjv(v):
    return (v[0] - v[1], -v[1])
def key(p, q):
    return frozenset([p, q])
want = set()
for v in E:
    p, q = (2 * v[0], 2 * v[1]), (-v[0], -v[1])
    want.add(min(key(p, q), key(conjv(p), conjv(q)), key=lambda s: sorted(s)))
got = set()
for h in run["hits"]:
    p, q = tuple(h["X"]), tuple(h["Y"])
    got.add(min(key(p, q), key(conjv(p), conjv(q)), key=lambda s: sorted(s)))
missing = [s for s in want if s not in got]
print("off-diagonal class 2X + (-X) = X: |E| =", len(E), "pairs up to conj:", len(want), "missing from run:", len(missing))
print("OFFDIAG", "EQUAL-SUBSET" if not missing else "MISSING", "total %.0fs" % (time.time() - t0))
