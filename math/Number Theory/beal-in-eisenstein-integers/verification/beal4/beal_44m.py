"""Beal over Z[w], case {4,4} with the two fourth powers on opposite sides (2026-12-15, making drive).

Conditional on the Beal paper's Theorem 1.3 (M < 2^55). Two of the three terms are fourth powers and they sit on
opposite sides of a + b = c, so the solution reads
    y^4 - x^4 = W,  W = z^k,  k >= 4,  x, y, z nonzero and pairwise coprime,
with |x|, |y| < 2^13.75, i.e. N(x)^4, N(y)^4 < 2^110, hence N(y - x), N(y + x) < 2^29.5.
(The same-side case x^4 + y^4 = W does not factor over Z[w]; it is not handled here.)

Lemma. y^4 - x^4 = (y - x)(y + x)(y^2 + x^2). For coprime x, y the three factors are pairwise coprime away from 2:
gcd(y - x, y + x) divides 2x and 2y; y^2 + x^2 = 2x^2 mod (y + x) and mod (y - x). 2 is prime (inert) in Z[w].
So for every prime pi != 2, v_pi(y - x) = v_pi(W) = k v_pi(z) or 0, and likewise for y + x:
    y - x = eps1 2^a1 c1^k,  y + x = eps2 2^a2 c2^k.
Class reduction (corrected 12-15 after the refuter: "every k >= 4" was false, e.g. k = 71): if z is not a unit,
N(z) >= 3 and 3^70 > 2^110 force k <= 69, and every 4 <= k <= 69 has a divisor K in {4, 6, 9} or a prime 5..67 (finite
loop: work/beal4-refute/check_classes.py); if z is a unit, W is a unit, hence a fifth power, and K = 5 with c = 1. With K | k both factors are in
    S_K = { eps 2^a c^K : 0 < N < 2^29.5 },
and x = (s2 - s1)/2, y = (s1 + s2)/2. So: for each K, every ordered pair (s1, s2) in S_K^2 with s1 = s2 mod 2,
N(x), N(y) within bound, x, y != 0; test W = y^4 - x^4 a K-th power exactly (integer K-th-root test on N(W) first).

Usage: python -I beal_44m.py [LOGB4] [--allS] [--mutant]
  LOGB4: bound N(x)^4, N(y)^4 < 2^LOGB4 (default 110). --allS: machinery check, S = every nonzero s in range.
  --mutant: drop a = 7 from S_9; the control (-64-128w)^4 - 64^4 = 8^9 must vanish.
"""
import sys, math, time, json, cmath
from multiprocessing import Pool

def emul(x, y):
    a, b = x; c, d = y
    return (a*c - b*d, a*d + b*c - b*d)

def enorm(x):
    a, b = x
    return a*a - a*b + b*b

def epow(x, e):
    r = (1, 0)
    while e:
        if e & 1: r = emul(r, x)
        x = emul(x, x); e >>= 1
    return r

def round_div(p, q):
    return (2*p + q) // (2*q)

def egcd(x, y):
    while y != (0, 0):
        c, d = y; n = enorm(y)
        num = emul(x, (c - d, -d))
        q = (round_div(num[0], n), round_div(num[1], n))
        qy = emul(q, y)
        r = (x[0] - qy[0], x[1] - qy[1])
        if enorm(r) >= enorm(y): raise RuntimeError("Euclid")
        x, y = y, r
    return x

UNITS = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]
SQ3 = math.sqrt(3.0)
CLASSES = [4, 6, 9] + [p for p in range(5, 68) if all(p % d for d in range(2, p))]

def elements_list(X):
    out = []
    bmax = int(math.isqrt(4*X // 3)) + 2
    for b in range(-bmax, bmax + 1):
        disc = 4*X - 3*b*b
        if disc <= 0: continue
        r = math.isqrt(disc)
        for a in range((b - r)//2 - 1, (b + r)//2 + 2):
            if (a, b) != (0, 0) and a*a - a*b + b*b < X:
                out.append((a, b))
    return out

def int_root_exact(n, m):
    r = round(n ** (1.0 / m))
    for t in (r - 1, r, r + 1):
        if t >= 1 and t**m == n:
            return t
    return None

def exact_root(v, e):
    a, b = v
    z = complex(a - b / 2.0, b * SQ3 / 2.0)
    if z == 0: return None
    if int_root_exact(enorm(v), e) is None: return None
    base = cmath.exp(cmath.log(z) / e)
    for k in range(e):
        c = base * cmath.exp(2j * math.pi * k / e)
        bb = round(2 * c.imag / SQ3)
        aa = round(c.real + bb / 2.0)
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                x = (aa + da, bb + db)
                if epow(x, e) == v:
                    return x
    return None

def build_S(K, lim2, mutant=False):
    """S_K = { eps 2^a c^K : 0 < N(s)^2 < lim2 } (lim2 = 2^(2*LOGS) so that half-integer LOGS is exact).
    mutant: drop a = 7 from S_9, which holds both y - x and y + x of the control (-64-128w)^4 - 64^4 = 8^9."""
    out = set()
    a = 0
    while (4**a)**2 < lim2:
        if mutant and K == 9 and a == 7:
            a += 1; continue
        X = 1
        while ((X + 1)**K * 4**a)**2 < lim2: X += 1
        two = epow((2, 0), a)
        for c in elements_list(X + 1):
            base = emul(two, epow(c, K))
            if enorm(base)**2 < lim2:
                for u in UNITS:
                    out.add(emul(u, base))
        a += 1
    return sorted(out)

G = {}
def init(LOGB4):
    G['LOGB4'] = LOGB4

def work(task):
    K, s1list, S = task
    B4 = 1 << G['LOGB4']
    bycls = {}
    for s in S:
        bycls.setdefault((s[0] & 1, s[1] & 1), []).append(s)
    hits, tested = [], 0
    for s1 in s1list:
        for s2 in bycls.get((s1[0] & 1, s1[1] & 1), []):
            x = ((s2[0] - s1[0]) // 2, (s2[1] - s1[1]) // 2)
            y = ((s1[0] + s2[0]) // 2, (s1[1] + s2[1]) // 2)
            if x == (0, 0) or y == (0, 0): continue
            if enorm(x)**4 >= B4 or enorm(y)**4 >= B4: continue
            tested += 1
            y4, x4 = epow(y, 4), epow(x, 4)
            W = (y4[0] - x4[0], y4[1] - x4[1])
            if W == (0, 0): continue
            z = exact_root(W, K)
            if z is not None:
                hits.append((K, x, y, W, z))
    return tested, hits

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    LOGB4 = int(args[0]) if args else 110
    allS = "--allS" in sys.argv
    mutant = "--mutant" in sys.argv
    assert LOGB4 % 2 == 0, "LOGB4 must be even (the S bound uses LOGB4/2 exactly)"
    t0 = time.time()
    lim2 = 1 << (LOGB4 // 2 + 4)            # N(y +- x) < 4 * 2^(LOGB4/4)  <=>  N^2 < 2^(LOGB4/2 + 4)
    if allS:
        X = 1
        while X * X < lim2: X += 1
        Sall = sorted(elements_list(X))
        S = {K: Sall for K in CLASSES}
    else:
        S = {K: build_S(K, lim2, mutant) for K in CLASSES}
    print(f"{{4,4}}- LOGB4={LOGB4} allS={allS}: |S_K| = " + ", ".join(f"{K}:{len(S[K])}" for K in CLASSES), flush=True)
    tasks = []
    for K in CLASSES:
        L = S[K]
        step = max(1, len(L) // 40)
        for i in range(0, len(L), step):
            tasks.append((K, L[i:i + step], L))
    tested, hits = 0, []
    with Pool(20, initializer=init, initargs=(LOGB4,)) as pool:
        for t, h in pool.imap_unordered(work, tasks, chunksize=1):
            tested += t; hits.extend(h)
    seen, uniq = set(), []
    for K, x, y, W, z in hits:
        if (x, y) not in seen:
            seen.add((x, y)); uniq.append((K, x, y, W, z))
    prim = [h for h in uniq if enorm(egcd(h[1], h[2])) == 1]
    print(f"pairs tested {tested}, hits {len(hits)}, distinct (x, y) {len(uniq)}: primitive {len(prim)}, "
          f"non-primitive {len(uniq) - len(prim)}; {time.time()-t0:.1f}s")
    for h in prim[:40]:
        print("  PRIMITIVE:", h)
    ctrl = any(h[3] == (1 << 27, 0) for h in uniq)   # (-64-128w)^4 - 64^4 = 2^27 = 8^9 (non-primitive)
    print(f"positive control (-64-128w)^4 - 64^4 = 8^9 found: {ctrl}")
    with open(f"result_44m_B{LOGB4}{'_allS' if allS else ''}{'_mut' if mutant else ''}.json", "w") as f:
        json.dump({"LOGB4": LOGB4, "allS": allS, "mutant": mutant, "control": ctrl,
                   "S_sizes": {K: len(S[K]) for K in CLASSES}, "tested": tested,
                   "primitive": [[list(h[1]), list(h[2]), list(h[3]), list(h[4]), h[0]] for h in prim],
                   "sample_nonprim": [[list(h[1]), list(h[2]), list(h[3]), list(h[4]), h[0]] for h in uniq if h not in prim][:8],
                   "all_pairs": sorted([[list(h[1]), list(h[2])] for h in uniq]) if LOGB4 <= 40 else None}, f)
    print("DONE", time.strftime("%H:%M:%S"))

if __name__ == "__main__":
    main()
