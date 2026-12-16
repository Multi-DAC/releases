"""GPU residue-filtered pair search for Beal over Z[w] (2026-12-15, making drive). Conditional on Theorem 1.3:
every term t of a primitive solution with exponents >= 4 has N(t) < 2^110 (default LOGN = 110).

mode 45  (two terms with exponents 4 and 5, the third term W in P>=6 = { z^k : k >= 6, N(z)^k < 2^LOGN }):
    the arrangements x^4 + v^5 = W, x^4 + W = v^5, v^5 + W = x^4 give x^4 = s*W + u with s = +-1 and u = +-v^5
    ranging over all fifth powers (v over all elements, (-v)^5 = -v^5). Pairs: A = P>=6, B = { v^5 : N(v)^5 < 2^LOGN },
    combos (s, +1) for s = +-1; test: a fourth power.
mode r2  (a term with exponent exactly 6 paired with a term of exponent >= 6; the third term's exponent in {4,5,6}):
    t in { a + b, b - a, a - b } with a in A = sixth powers, b in B = P>=6; test: an e-th power, e in {4, 5, 6}.

Filter: residues at split primes q (ideal (q, w - r)); a K-th power maps to a K-th power residue or 0, so the filter
has no false negatives. Survivors: exact K-th root on the CPU (complex root, lattice rounding, exact powering).

Usage: python -I gpu_pairs.py MODE [LOGN] [--mutant] [--rows R]
  --mutant: complement the e = 4 table at the first prime (mode 45: the control 2^21 - 2^20 = 32^4 must vanish;
            mode r2: the e = 4 hits vanish, the e = 5 control 16^6 + 2^24 = 32^5 stays).
"""
import sys, os, math, time, json, cmath
import numpy as np
import torch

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

def elements_np(X):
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

def max_norm(e, LOGN):
    """Largest X with X^e < 2^LOGN."""
    B = 1 << LOGN
    X = int(round(B ** (1.0 / e))) + 2
    while X ** e >= B: X -= 1
    return X

def build_P(E0, LOGN, only=None):
    """Distinct values x^e, e >= E0 (or e == only), N(x)^e < 2^LOGN, plus unit powers."""
    vals = set()
    e = E0
    while True:
        X = max_norm(e, LOGN)
        if X < 3 and e > E0 + 6: break
        if only is None or e == only:
            xa, xb = elements_np(X + 1)
            for a, b in zip(xa.tolist(), xb.tolist()):
                vals.add(epow((a, b), e))
        if only is not None and e >= only: break
        e += 1
    for e2 in ([only] if only else range(E0, E0 + 6)):
        for u in UNITS:
            vals.add(epow(u, e2))
    return sorted(vals, key=enorm)

def split_primes(m, count):
    out, q = [], m + 1
    while len(out) < count:
        if all(q % p for p in range(2, int(q**0.5) + 1)):
            r = next(t for t in range(2, q) if (t*t + t + 1) % q == 0)
            out.append((q, r))
        q += m
    return out

def exact_root(v, e):
    a, b = v
    z = complex(a - b / 2.0, b * SQ3 / 2.0)
    if z == 0: return None
    n = enorm(v); r = round(n ** (1.0 / e))
    if not any(t >= 1 and t**e == n for t in (r - 1, r, r + 1)): return None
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

def residues(re, im, primes, power=1):
    """T(x^power) mod q for each prime, as int32 numpy arrays; re, im are int64 numpy arrays of x."""
    out = []
    for q, r in primes:
        t = (re % q + (im % q) * r) % q
        tp = np.ones_like(t)
        for _ in range(power):
            tp = (tp * t) % q
        out.append(tp.astype(np.int32))
    return out

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    mode = args[0]; LOGN = int(args[1]) if len(args) > 1 else 110
    mutant = '--mutant' in sys.argv
    dev = torch.device('cuda')
    t0 = time.time()
    if mode == '45':
        Avals = build_P(6, LOGN)
        X5 = max_norm(5, LOGN)
        vre, vim = elements_np(X5 + 1)
        Bdesc = ('v', vre, vim)           # B = v^5, residues from v
        combos = [(1, 1), (-1, 1)]
        exps = [4]
        primes = split_primes(12, 16)
        rows = 8
    elif mode == 'r2':
        Avals = build_P(6, LOGN, only=6)
        Bvals = build_P(6, LOGN)
        Bdesc = ('vals', Bvals)
        combos = [(1, 1), (-1, 1), (1, -1)]
        exps = [4, 5, 6]
        primes = split_primes(60, 12)
        rows = 256
    else:
        sys.exit("mode is 45 or r2")
    rows = int(sys.argv[sys.argv.index('--rows') + 1]) if '--rows' in sys.argv else rows
    are = np.array([p[0] for p in Avals], dtype=np.int64); aim = np.array([p[1] for p in Avals], dtype=np.int64)
    TA = residues(are, aim, primes)
    if Bdesc[0] == 'v':
        TB = residues(Bdesc[1], Bdesc[2], primes, power=5)
        nB = len(Bdesc[1])
    else:
        bre = np.array([p[0] for p in Bdesc[1]], dtype=np.int64); bim = np.array([p[1] for p in Bdesc[1]], dtype=np.int64)
        TB = residues(bre, bim, primes)
        nB = len(bre)
    nA = len(Avals)
    TAg = [torch.from_numpy(t).to(dev) for t in TA]
    TBg = [torch.from_numpy(t).to(dev) for t in TB]
    tabs = {}
    for e in exps:
        for k, (q, r) in enumerate(primes):
            t = np.zeros(q, dtype=bool)
            for a in range(q): t[pow(a, e, q)] = True
            if mutant and e == 4 and k == 0: t = ~t
            tabs[(e, k)] = torch.from_numpy(t).to(dev)
    print(f"mode {mode} LOGN={LOGN} mutant={mutant}: |A| = {nA}, |B| = {nB}, combos {combos}, exps {exps}, "
          f"primes {[q for q, r in primes]}, setup {time.time()-t0:.1f}s", flush=True)
    t1 = time.time()
    surv = []   # (combo index, e, i, j)
    first_pass = 0
    for ci, (sa, sb) in enumerate(combos):
        for lo in range(0, nA, rows):
            hi = min(nA, lo + rows)
            q0 = primes[0][0]
            res0 = torch.remainder(sa * TAg[0][lo:hi, None] + sb * TBg[0][None, :], q0)
            first_pass += res0.numel()
            for e in exps:
                ii, jj = torch.nonzero(tabs[(e, 0)][res0], as_tuple=True)
                ii = ii + lo
                for k in range(1, len(primes)):
                    if ii.numel() == 0: break
                    q = primes[k][0]
                    res = torch.remainder(sa * TAg[k][ii] + sb * TBg[k][jj], q)
                    keep = tabs[(e, k)][res]
                    ii, jj = ii[keep], jj[keep]
                if ii.numel():
                    for i, j in zip(ii.tolist(), jj.tolist()):
                        surv.append((ci, e, i, j))
            del res0
            if (lo // rows) % 4000 == 0:
                print(f"    combo {ci} row {lo}/{nA}, survivors {len(surv)}, {time.time()-t1:.0f}s", flush=True)
        print(f"  combo {ci} done: survivors so far {len(surv)}, {time.time()-t1:.1f}s", flush=True)
    print(f"first-pass residues {first_pass:.3e} (x {len(exps)} exps), survivors {len(surv)}, GPU {time.time()-t1:.1f}s", flush=True)
    hits = []
    for ci, e, i, j in surv:
        sa, sb = combos[ci]
        a = Avals[i]
        if Bdesc[0] == 'v':
            v = (int(Bdesc[1][j]), int(Bdesc[2][j])); b = epow(v, 5); bdesc = ('v', v)
        else:
            b = Bdesc[1][j]; bdesc = ('b', b)
        t = (sa * a[0] + sb * b[0], sa * a[1] + sb * b[1])
        if t == (0, 0): continue
        x = exact_root(t, e)
        if x is not None:
            g = egcd(a, b)
            hits.append({"combo": [sa, sb], "e": e, "a": list(a), "b": list(b), "t": list(t), "root": list(x),
                         "bdesc": [bdesc[0], list(bdesc[1])], "primitive": enorm(g) == 1,
                         "all_units": enorm(a) == 1 and enorm(b) == 1 and enorm(t) == 1})
    prim = [h for h in hits if h["primitive"]]
    nonunit = [h for h in prim if not h["all_units"]]
    print(f"exact hits {len(hits)}: primitive {len(prim)} (all-unit {len(prim) - len(nonunit)}, non-unit {len(nonunit)}); "
          f"non-primitive {len(hits) - len(prim)}; total {time.time()-t0:.1f}s")
    for h in nonunit[:40]:
        print("  PRIMITIVE NON-UNIT:", h)
    if mode == '45':
        ctrl = any(h["e"] == 4 and h["a"] == [1 << 21, 0] and h["b"] == [-(1 << 20), 0] and h["combo"] == [1, 1] for h in hits)
        print(f"positive control 2^21 + (-16)^5 = 32^4 found: {ctrl}")
    else:
        ctrl = any(h["e"] == 5 and h["a"] == [1 << 24, 0] and h["b"] == [1 << 24, 0] and h["combo"] == [1, 1] for h in hits)
        print(f"positive control 16^6 + 2^24 = 32^5 found: {ctrl}")
    with open(f"result_gpu_{mode}_N{LOGN}{'_mut' if mutant else ''}.json", "w") as f:
        json.dump({"mode": mode, "LOGN": LOGN, "mutant": mutant, "nA": nA, "nB": nB, "survivors": len(surv),
                   "hits": len(hits), "primitive_unit": len(prim) - len(nonunit), "primitive_nonunit": nonunit,
                   "control": ctrl, "all_hits": [[h["combo"], h["e"], h["a"], h["b"]] for h in hits] if LOGN <= 64 else None}, f)
    print("DONE", time.strftime("%H:%M:%S"))

if __name__ == "__main__":
    main()
