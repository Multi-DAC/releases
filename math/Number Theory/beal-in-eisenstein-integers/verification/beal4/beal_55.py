"""Beal over Z[w], case {5,5}: two of the three terms are fifth powers (2026-12-15, making drive).

Conditional on the Beal paper's Theorem 1.3 (main.tex l.245-251: M < 2^55 for primitive sums of 4-full
Eisenstein integers). Fifth powers absorb sign ((-x)^5 = -x^5), so every such solution can be written
    x^5 + y^5 = W,  W = z^k,  k >= 4,  x, y, z nonzero and pairwise coprime,
with |x|, |y| < 2^11, i.e. N(x), N(y) < 2^22, hence N(x + y) < 2^24.

Lemma. x^5 + y^5 = (x + y) Q with Q = x^4 - x^3 y + x^2 y^2 - x y^3 + y^4. Q(x, y) = Q(x, -x) = 5 x^4 mod (x + y),
so gcd(x + y, Q) divides 5 x^4, and it is prime to x (a prime dividing x and x + y divides y), so it divides 5,
which is prime (inert) in Z[w]. Hence v_pi(x + y) = v_pi(W) = k v_pi(z) for every prime pi != 5:
    x + y = eps * 5^a * c^k   (eps a unit, a >= 0, c in Z[w]).
Class reduction (corrected 12-15 after the refuter: "every k >= 4" was false, e.g. k = 71): if z is not a unit,
N(z) >= 3 and 3^70 > 2^110 force k <= 69, and every 4 <= k <= 69 has a divisor K in {3, 4} or a prime 5..67 (finite
loop: work/beal4-refute/check_classes.py); if z is a unit, W is a unit, hence a fifth power, and K = 5 with c = 1. Then W is a K-th power and x + y = eps 5^a (c^(k/K))^K. So it suffices, for each
class K, to scan s in S_K = { eps 5^a c^K : 0 < N < 2^24 } and x with N(x) < 2^22, y = s - x, 0 < N(y) < 2^22, and
test whether W = x^5 + y^5 is a K-th power. K = 3 hits must then be checked for being a perfect m-th power with
m >= 4 (Beal needs exponent >= 4); the report lists them all.

Test: residue filter at split primes q = 1 mod 3K (ideal (q, w - r)), sound (a K-th power maps to a K-th power
residue or 0); survivors get an exact K-th root search (complex root, lattice rounding, exact powering).

Usage: python -I beal_55.py [LOGB] [--workers K] [--mutant] [--sizes] [--allS]
  LOGB: N(x), N(y) < 2^LOGB (default 22 = Theorem 1.3). Smaller for the brute-force comparison.
  --mutant: complement the K = 4 residue tables; the control 8^5 + 8^5 = 16^4 must then be missed.
  --allS: machinery check, no lemma: every s with 0 < N(s) < 2^(LOGB+2) in every class (small LOGB only).
"""
import sys, math, time, json, cmath
import numpy as np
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
CLASSES = [3, 4] + [p for p in range(5, 68) if all(p % d for d in range(2, p))]

def elements_list(X):
    """All nonzero a + b w with N < X, as a Python list (small X only)."""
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

def elements_np(X):
    """All nonzero a + b w with N < X, as two int64 arrays (vectorised per b)."""
    A, B = [], []
    bmax = int(math.isqrt(4*X // 3)) + 2
    for b in range(-bmax, bmax + 1):
        disc = 4*X - 3*b*b
        if disc <= 0: continue
        r = math.isqrt(disc)
        a = np.arange((b - r)//2 - 1, (b + r)//2 + 2, dtype=np.int64)
        n = a*a - a*b + b*b
        keep = (n < X) & ~((a == 0) & (b == 0))
        A.append(a[keep]); B.append(np.full(int(keep.sum()), b, dtype=np.int64))
    return np.concatenate(A), np.concatenate(B)

def build_S(K, LOGS):
    """S_K = { eps 5^a c^K : 0 < N < 2^LOGS }."""
    lim = 1 << LOGS
    out = set()
    a = 0
    while 25**a < lim:
        five = epow((5, 0), a)
        X = 1
        while (X + 1)**K * 25**a < lim: X += 1      # N(c) <= X
        for c in elements_list(X + 1):
            base = emul(five, epow(c, K))
            if enorm(base) < lim:
                for u in UNITS:
                    out.add(emul(u, base))
        a += 1
    return sorted(out)

def split_primes(K, count):
    out = []
    m = 3 * K // math.gcd(3, K)
    q = m + 1
    while len(out) < count:
        if q > 3 and all(q % p for p in range(2, int(q**0.5) + 1)):
            r = next(t for t in range(2, q) if (t*t + t + 1) % q == 0)
            out.append((q, r))
        q += m
    return out

NPRIMES = {3: 14, 4: 10}
PR = {K: split_primes(K, NPRIMES.get(K, 8)) for K in CLASSES}

def tables(mutant):
    tabs, p5 = {}, {}
    for K in CLASSES:
        for q, r in PR[K]:
            t = np.zeros(q, dtype=bool)
            for a in range(q):
                t[pow(a, K, q)] = True
            if mutant and K == 4:
                t = ~t
            tabs[(K, q)] = t
            p5[q] = np.array([pow(a, 5, q) for a in range(q)], dtype=np.int64)
    return tabs, p5

def exact_root(v, e):
    a, b = v
    z = complex(a - b / 2.0, b * SQ3 / 2.0)
    if z == 0: return None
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

G = {}
def init(S, tabs, p5, LOGB):
    G['S'], G['tabs'], G['p5'], G['LOGB'] = S, tabs, p5, LOGB

def work(chunk):
    xa, xb = chunk
    S, tabs, p5 = G['S'], G['tabs'], G['p5']
    lim = 1 << G['LOGB']
    surv, hits = 0, []
    for K in CLASSES:
        prs = PR[K]
        Tx = [(xa % q + (xb % q) * r) % q for q, r in prs]
        Tx5 = [p5[q][T] for (q, r), T in zip(prs, Tx)]
        for (sa, sb) in S[K]:
            ya = sa - xa; yb = sb - xb
            ny = ya*ya - ya*yb + yb*yb
            idx = np.nonzero((ny < lim) & (ny > 0))[0]
            for (q, r), T, T5 in zip(prs, Tx, Tx5):
                Ts = (sa % q + (sb % q) * r) % q
                res = (T5[idx] + p5[q][(Ts - T[idx]) % q]) % q
                idx = idx[tabs[(K, q)][res]]
                if len(idx) == 0: break
            surv += len(idx)
            for i in idx:
                x = (int(xa[i]), int(xb[i])); y = (sa - x[0], sb - x[1])
                x5, y5 = epow(x, 5), epow(y, 5)
                W = (x5[0] + y5[0], x5[1] + y5[1])
                z = exact_root(W, K)
                if z is not None:
                    hits.append((K, (sa, sb), x, y, W, z))
    return surv, hits

def perfect_exponents(W, top=70):
    """All m >= 2 with W an m-th power in Z[w] (m < top)."""
    n = enorm(W)
    out = []
    for m in range(2, top):
        # exact integer m-th root (refuter 12-15: the float guess with +-1 missed m = 2 near N = 2^110)
        r = math.isqrt(n) if m == 2 else int(round(n ** (1.0 / m)))
        while r > 0 and r**m > n: r -= 1
        while (r + 1)**m <= n: r += 1
        if r >= 1 and r**m == n:
            if exact_root(W, m) is not None:
                out.append(m)
    return out

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    LOGB = int(args[0]) if args else 22
    workers = int(sys.argv[sys.argv.index('--workers') + 1]) if '--workers' in sys.argv else 20
    mutant = '--mutant' in sys.argv
    t0 = time.time()
    S = {K: build_S(K, LOGB + 2) for K in CLASSES}
    if "--allS" in sys.argv:   # machinery check: no lemma, every s with 0 < N(s) < 2^(LOGB+2)
        allS = sorted(elements_list(1 << (LOGB + 2)))
        S = {K: allS for K in CLASSES}
    print(f"{{5,5}} LOGB={LOGB} mutant={mutant}: |S_K| = " +
          ", ".join(f"{K}:{len(S[K])}" for K in CLASSES) + f"; total {sum(len(v) for v in S.values())}", flush=True)
    if '--sizes' in sys.argv:
        return
    xa, xb = elements_np(1 << LOGB)
    print(f"x elements: {len(xa)}; built in {time.time()-t0:.1f}s", flush=True)
    tabs, p5 = tables(mutant)
    nch = max(1, workers * 3)
    chunks = [(xa[i::nch].copy(), xb[i::nch].copy()) for i in range(nch)]
    t1 = time.time()
    surv, hits = 0, []
    with Pool(workers, initializer=init, initargs=(S, tabs, p5, LOGB)) as pool:
        for sv, h in pool.imap_unordered(work, chunks, chunksize=1):
            surv += sv; hits.extend(h)
    print(f"residue survivors {surv}, exact hits {len(hits)}, search {time.time()-t1:.1f}s", flush=True)
    # dedupe unordered {x, y}
    seen, uniq = set(), []
    for K, s, x, y, W, z in hits:
        key = (min(x, y), max(x, y))
        if key not in seen:
            seen.add(key); uniq.append((K, s, x, y, W, z))
    prim = [h for h in uniq if enorm(egcd(h[2], h[3])) == 1]
    nonprim = [h for h in uniq if enorm(egcd(h[2], h[3])) != 1]
    unit_only = [h for h in prim if enorm(h[2]) == 1 and enorm(h[3]) == 1 and enorm(h[4]) == 1]
    nonunit = [h for h in prim if h not in unit_only]
    print(f"unordered hits {len(uniq)}: primitive {len(prim)} (all-unit {len(unit_only)}, with a non-unit {len(nonunit)}); "
          f"non-primitive {len(nonprim)}")
    report = []
    for K, s, x, y, W, z in nonunit:
        pe = perfect_exponents(W)
        beal = [m for m in pe if m >= 4]
        print(f"  PRIMITIVE NON-UNIT K={K}: {x}^5 + {y}^5 = {W} = {z}^{K}; W perfect exponents {pe}; Beal (m>=4): {beal}")
        report.append({"K": K, "x": list(x), "y": list(y), "W": list(W), "z": list(z), "perfect": pe, "beal": beal})
    for h in unit_only[:4]:
        print("  unit:", h)
    ctrl = [h for h in nonprim if h[0] == 4 and {h[2], h[3]} == {(8, 0)}]
    print(f"positive control 8^5 + 8^5 = 16^4 (class 4) found: {bool(ctrl)}")
    tag = ("_mut" if mutant else "") + ("_allS" if "--allS" in sys.argv else "")
    with open(f"result_55_B{LOGB}{tag}.json", "w") as f:
        json.dump({"LOGB": LOGB, "mutant": mutant, "S_sizes": {K: len(S[K]) for K in CLASSES}, "survivors": surv,
                   "hits": len(uniq), "primitive_unit": len(unit_only), "primitive_nonunit": report,
                   "nonprimitive": len(nonprim), "control": bool(ctrl),
                   "primitive_pairs": sorted([[min(h[2], h[3]), max(h[2], h[3])] for h in prim]),
                   "all_pairs": sorted([[min(h[2], h[3]), max(h[2], h[3])] for h in uniq]) if LOGB <= 10 else None}, f)
    print("DONE", time.strftime("%H:%M:%S"))

if __name__ == "__main__":
    main()
