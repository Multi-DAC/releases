"""Beal over Z[w], region R1: exactly one exponent in {4,5,6}, the other two >= 7 (2026-12-15, making drive).

Conditional on Theorem 1.3 (M < 2^55): the two large terms lie in P = { x^e : e >= 7, N(x)^e < 2^110 }.
A solution a + b = c has its small-exponent term either as c (then c = a + b, a, b in P) or as a or b
(then it equals c - b with b, c in P). So for every pair from P we test whether u + v (unordered) and
u - v (ordered) is a perfect 4th, 5th or 6th power in Z[w].

Test: (1) residue filter modulo split prime ideals (q, w - r), q = 1 mod 60, r^2 + r + 1 = 0 mod q:
a true e-th power maps to an e-th power residue (or 0). Sound: no false negatives.
(2) survivors: exact test by candidate roots (complex e-th root times all e-th roots of unity, rounded to the
lattice), checked by exact Python-integer powering.

Usage: python -I beal_one_small.py [LOGN] [--workers K] [--mutant]
  --mutant: complement the 4th-power residue table; the control 2^7 + 2^7 = 4^4 must then be missed.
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

def elements_below(X):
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

UNITS = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]
SQ3 = math.sqrt(3.0)

def build_P(E0, LOGN):
    B = 1 << LOGN
    vals = {}
    e = E0
    while True:
        X = int(round(B ** (1.0 / e))) + 2
        while X ** e >= B: X -= 1
        if X < 3 and e > E0 + 6: break
        for x in elements_below(X + 1):
            vals.setdefault(epow(x, e), []).append((x, e))
        e += 1
    for e2 in range(E0, E0 + 6):
        for u in UNITS:
            vals.setdefault(epow(u, e2), []).append((u, e2))
    return vals

def split_primes(count):
    out = []
    q = 61
    while len(out) < count:
        if q % 60 == 1 and all(q % p for p in range(2, int(q**0.5) + 1)):
            r = next(t for t in range(2, q) if (t*t + t + 1) % q == 0)
            out.append((q, r))
        q += 60
    return out

PRIMES = split_primes(8)
EXPS = (4, 5, 6)

def residue_tables():
    tabs = {}
    for q, r in PRIMES:
        for e in EXPS:
            t = np.zeros(q, dtype=bool)
            for a in range(q):
                t[pow(a, e, q)] = True
            tabs[(q, e)] = t
    return tabs

def exact_root(v, e):
    """Return x in Z[w] with x^e == v, or None. v = (a, b)."""
    a, b = v
    z = complex(a - b / 2.0, b * SQ3 / 2.0)
    if z == 0: return None
    base = z ** (1.0 / e) if z.imag != 0 or z.real > 0 else cmath.exp(cmath.log(z) / e)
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
def init(re, im, tabs, mutant):
    G['re'], G['im'], G['tabs'] = re, im, tabs
    G['T'] = [((re % q) + (im % q) * r) % q for q, r in PRIMES]
    G['mutant'] = mutant

def filt(i, idx, sign, e):
    """Progressive residue filter: keep j in idx with u_i + sign*u_j passing every prime for exponent e."""
    for (q, r), T in zip(PRIMES, G['T']):
        res = (T[i] + sign * T[idx]) % q
        tab = G['tabs'][(q, e)]
        if G['mutant'] and e == 4:
            tab = ~tab
        idx = idx[tab[res]]
        if len(idx) == 0:
            break
    return idx

def work(block):
    lo, hi = block
    re, im = G['re'], G['im']
    n = len(re)
    allidx = np.arange(n)
    cands = []
    for i in range(lo, hi):
        for e in EXPS:
            for j in filt(i, allidx[i:], 1, e):          # sums u_i + u_j, j >= i
                cands.append(('+', i, int(j), e, int(re[i] + re[j]), int(im[i] + im[j])))
            for j in filt(i, allidx, -1, e):             # differences u_i - u_j, j != i
                if j != i:
                    cands.append(('-', i, int(j), e, int(re[i] - re[j]), int(im[i] - im[j])))
    out = []
    for op, i, j, e, a, b in cands:
        x = exact_root((a, b), e)
        if x is not None:
            out.append((op, i, j, e, x))
    return len(cands), out

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    LOGN = int(args[0]) if args else 110
    workers = int(sys.argv[sys.argv.index('--workers') + 1]) if '--workers' in sys.argv else 20
    mutant = '--mutant' in sys.argv
    t0 = time.time()
    vals = build_P(7, LOGN)
    P = sorted(vals, key=enorm)
    re = np.array([p[0] for p in P], dtype=np.int64)
    im = np.array([p[1] for p in P], dtype=np.int64)
    tabs = residue_tables()
    print(f"R1 LOGN={LOGN} mutant={mutant}: |P>=7| = {len(P)}, primes {PRIMES}, built {time.time()-t0:.1f}s", flush=True)
    n = len(P)
    step = max(1, n // (workers * 40))
    blocks = [(s, min(n, s + step)) for s in range(0, n, step)]
    t1 = time.time()
    ncand, sols = 0, []
    with Pool(workers, initializer=init, initargs=(re, im, tabs, mutant)) as pool:
        for nc, out in pool.imap_unordered(work, blocks, chunksize=1):
            ncand += nc; sols.extend(out)
    print(f"tests {1.5*n*n:.3e}, residue survivors {ncand}, exact powers {len(sols)}, search {time.time()-t1:.1f}s", flush=True)
    prim, nonprim = [], []
    for op, i, j, e, x in sols:
        u, v = P[i], P[j]
        if op == '+':   # u + v = x^e
            trip = (u, v, epow(x, e)); g = egcd(u, v)
        else:           # u - v = x^e  ->  x^e + v = u
            trip = (epow(x, e), v, u); g = egcd(u, v)
        (prim if enorm(g) == 1 else nonprim).append((op, e, trip, x, vals[u][:2], vals[v][:2]))
    unit_only = [t for t in prim if all(enorm(s) == 1 for s in t[2])]
    nonunit = [t for t in prim if not all(enorm(s) == 1 for s in t[2])]
    print(f"primitive {len(prim)} (units only: {len(unit_only)}, with a non-unit: {len(nonunit)}); non-primitive {len(nonprim)}")
    for t in nonunit[:60]:
        print("  NON-UNIT PRIMITIVE:", t)
    for t in unit_only[:6]:
        print("  unit:", t)
    print("sample non-primitive:", nonprim[:3])
    known = [t for t in nonprim if t[0] == '+' and t[1] == 4 and t[2][0] == (128, 0) and t[2][1] == (128, 0)]
    print(f"positive control 2^7 + 2^7 = 4^4 found: {bool(known)}")
    tag = "_mut" if mutant else ""
    with open(f"result_R1_N{LOGN}{tag}.json", "w") as f:
        json.dump({"LOGN": LOGN, "P": n, "survivors": ncand, "exact": len(sols),
                   "primitive_nonunit": [[t[0], t[1], [list(s) for s in t[2]], list(t[3])] for t in nonunit],
                   "primitive_unit": len(unit_only), "nonprimitive": len(nonprim),
                   "all_hits": ([[op, e, list(P[i]), list(P[j])] for op, i, j, e, x in sols] if LOGN <= 64 else None)}, f)
    print("DONE", time.strftime("%H:%M:%S"))

if __name__ == "__main__":
    main()
