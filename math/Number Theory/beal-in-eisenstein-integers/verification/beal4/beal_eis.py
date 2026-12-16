"""Beal over the Eisenstein integers, region "every exponent >= E0" (2026-12-15, making drive).

Claim searched (conditional on the Beal paper's Theorem 1.3, thm:eisenstein, main.tex l.245-251:
"Every primitive sum of 4-full Eisenstein integers satisfies H<37.54, M<2^55", M = largest complex modulus):

  If x^i + y^j = z^k with x, y, z in Z[w] nonzero and pairwise coprime, i, j, k >= E0 (>= 4),
  then |x^i|, |y^j|, |z^k| < 2^55, i.e. N(x)^i, N(y)^j, N(z)^k < 2^110.

So every solution is a + b = c with a, b, c in P = { x^e : e >= E0, x != 0, N(x)^e < 2^110 }.
A non-unit has N(x) >= 3 and 3^70 > 2^110, so exponents >= 70 contribute only units, which are already in P
(for E0 <= 7 every unit is a 7th power, gcd(7,6)=1; for larger E0 the script adds unit^e for e in E0..E0+5).

The search: every unordered pair {a, b} from P, test a + b in P (hash, then exact compare). Hits are then split
into primitive (gcd(a,b) a unit) and non-primitive. Elements are a + b*w with w^2 = -1 - w.

Usage: python -I beal_eis.py E0 [LOGN] [--mutant] [--workers K]
  LOGN: search bound N(value) < 2^LOGN (default 110 = Theorem 1.3); smaller for controls.
  --mutant: drop -w^2 (the unit solution 1 + w = -w^2's sum) from the lookup set; the unit hits must change.
"""
import sys, math, time, json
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

def ediv_round(x, y):
    # nearest-integer quotient x / y in Z[w]: x * conj(y) / N(y); conj(c + d w) = (c - d) - d w
    c, d = y
    n = enorm(y)
    num = emul(x, (c - d, -d))
    q = (round_div(num[0], n), round_div(num[1], n))
    return q

def round_div(p, q):
    # nearest integer to p/q, q > 0, exact
    return (2*p + q) // (2*q)

def egcd(x, y):
    while y != (0, 0):
        q = ediv_round(x, y)
        r = (x[0] - emul(q, y)[0], x[1] - emul(q, y)[1])
        if enorm(r) >= enorm(y):
            raise RuntimeError("Euclid step failed")
        x, y = y, r
    return x

def elements_below(X):
    """All nonzero a + b w with N < X (X an int)."""
    out = []
    bmax = int(math.isqrt(4*X // 3)) + 2
    for b in range(-bmax, bmax + 1):
        # a^2 - a b + b^2 < X  <=>  (2a - b)^2 < 4X - 3b^2
        disc = 4*X - 3*b*b
        if disc <= 0: continue
        r = math.isqrt(disc)
        lo = (b - r) // 2 - 1; hi = (b + r) // 2 + 1
        for a in range(lo, hi + 1):
            if (a, b) != (0, 0) and a*a - a*b + b*b < X:
                out.append((a, b))
    return out

UNITS = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]  # 1, w, w^2, -1, -w, -w^2

def build_P(E0, LOGN):
    B = 1 << LOGN
    vals = {}
    e = E0
    while True:
        # largest X with X^e < B: elements with N(x) <= X
        X = int(round(B ** (1.0 / e))) + 2
        while X ** e >= B: X -= 1
        if X < 3 and e > E0 + 6: break   # only units remain; units handled below
        for x in elements_below(X + 1):
            v = epow(x, e)
            vals.setdefault(v, []).append((x, e))
        e += 1
    for e2 in range(E0, E0 + 6):
        for u in UNITS:
            v = epow(u, e2)
            vals.setdefault(v, []).append((u, e2))
    return vals

K1 = np.int64(-7046029254386353131)  # odd 64-bit multiplier (wraps)

def keys(re, im):
    with np.errstate(over='ignore'):
        return re * K1 + im

G = {}
def init(re, im, skeys, order, look_re, look_im):
    G['re'], G['im'], G['sk'], G['ord'], G['lre'], G['lim'] = re, im, skeys, order, look_re, look_im

def work(block):
    lo, hi = block
    re, im, sk, order, lre, lim = G['re'], G['im'], G['sk'], G['ord'], G['lre'], G['lim']
    n = len(re)
    hits = []
    for i in range(lo, hi):
        sre = re[i] + re[i:]
        sim = im[i] + im[i:]
        k = keys(sre, sim)
        pos = np.searchsorted(sk, k)
        pos[pos >= len(sk)] = len(sk) - 1
        cand = np.nonzero(sk[pos] == k)[0]
        for c in cand:
            # scan every slot with this key (refuter 12-15: comparing against the first slot only can drop a sum
            # equal to a later value with the same key; the E7/N110 set has no collisions, but the code must not rely on it)
            p = pos[c]
            while p < len(sk) and sk[p] == k[c]:
                idx = order[p]
                if lre[idx] == sre[c] and lim[idx] == sim[c]:
                    hits.append((int(i), int(i + c), int(idx)))
                    break
                p += 1
    return hits

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    E0 = int(args[0]); LOGN = int(args[1]) if len(args) > 1 else 110
    mutant = '--mutant' in sys.argv
    workers = 20
    if '--workers' in sys.argv:
        workers = int(sys.argv[sys.argv.index('--workers') + 1])
    assert E0 >= 4
    est = sum(3.63 * 2 ** (LOGN / e) for e in range(E0, 80))
    if est > 5e6 and '--force' not in sys.argv:
        sys.exit(f"REFUSED: estimated |P| = {est:.3g} > 5e6 (pairs would be {est*est/2:.2g})")
    t0 = time.time()
    vals = build_P(E0, LOGN)
    items = sorted(vals.items(), key=lambda kv: enorm(kv[0]))
    P = [kv[0] for kv in items]
    maxabs = max(max(abs(a), abs(b)) for a, b in P)
    assert maxabs < (1 << 62) // 4, "coordinates too large for int64 sums"
    re = np.array([a for a, b in P], dtype=np.int64)
    im = np.array([b for a, b in P], dtype=np.int64)
    # lookup set (mutant: drop -w^2)
    look = list(range(len(P)))
    if mutant:
        look = [t for t in look if P[t] != (1, 1)]
    lre, lim = re[look], im[look]
    lk = keys(lre, lim)
    order_l = np.argsort(lk, kind='stable')
    sk = lk[order_l]
    # map sorted position -> index into P
    look_arr = np.array(look, dtype=np.int64)
    order = look_arr[order_l]
    print(f"E0={E0} LOGN={LOGN} mutant={mutant}: |P| = {len(P)} distinct values "
          f"({sum(len(v) for v in vals.values())} representations), built in {time.time()-t0:.1f}s; "
          f"distinct lookup keys {len(np.unique(sk))} of {len(sk)}", flush=True)
    n = len(P)
    step = max(1, n // (workers * 40))
    blocks = [(s, min(n, s + step)) for s in range(0, n, step)]
    t1 = time.time()
    hits = []
    with Pool(workers, initializer=init, initargs=(re, im, sk, order, re, im)) as pool:
        for h in pool.imap_unordered(work, blocks, chunksize=1):
            hits.extend(h)
    print(f"pairs {n*(n+1)//2:.3e}, hits {len(hits)}, search {time.time()-t1:.1f}s", flush=True)
    prim, nonprim = [], []
    for i, j, c in hits:
        a, b, s = P[i], P[j], P[c]
        g = egcd(a, b)
        (prim if enorm(g) == 1 else nonprim).append((a, b, s))
    allunit = all(enorm(a) == 1 and enorm(b) == 1 and enorm(s) == 1 for a, b, s in prim)
    print(f"primitive hits {len(prim)} (all three terms units: {allunit}); non-primitive hits {len(nonprim)}")
    nonunit = [(a, b, s) for a, b, s in prim if not (enorm(a) == 1 and enorm(b) == 1 and enorm(s) == 1)]
    for a, b, s in nonunit[:50]:
        print("  NON-UNIT PRIMITIVE:", a, "+", b, "=", s, "reps", vals[a][:3], vals[b][:3], vals[s][:3])
    for a, b, s in prim[:12]:
        print("  primitive:", a, "+", b, "=", s)
    # positive control: the non-primitive family 2^e + 2^e = 2^(e+1) must appear when in range
    two = [(a, b, s) for a, b, s in nonprim if a == b and a[1] == 0 and s[1] == 0 and a[0] > 0 and (a[0] & (a[0]-1)) == 0]
    print(f"control 2^e+2^e=2^(e+1) hits: {len(two)}; sample nonprimitive: {nonprim[:3]}")
    out = {"E0": E0, "LOGN": LOGN, "mutant": mutant, "P": len(P), "hits": len(hits),
           "primitive": [[list(a), list(b), list(s)] for a, b, s in prim],
           "nonunit_primitive": [[list(a), list(b), list(s)] for a, b, s in nonunit],
           "nonprimitive_count": len(nonprim)}
    with open(f"result_E{E0}_N{LOGN}{'_mut' if mutant else ''}.json", "w") as f:
        json.dump(out, f)
    print("DONE", time.strftime("%H:%M:%S"))

if __name__ == "__main__":
    main()
