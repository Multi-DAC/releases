"""S5 lemma-path check (lane bealcode fork, 2026-12-15). The README's brute comparison runs beal_44m.py --allS, which
replaces every S_K by all elements (main(): `if allS: ... S = {K: Sall for K in CLASSES}`), so build_S -- the lemma's
generator -- is never compared. This script runs the real build_S + work() (not --allS) and compares with
independent code (own arithmetic, mpmath K-th roots, membership test by stripping 2 and an exact integer K-th root
of the norm plus a box scan for c):
  C1  S_K == { eps 2^a c^K : 0 < N(s)^2 < lim2 } by membership over every element, every K, at LOGB4 = 40 and 56.
  C2  LOGB4 = 32: per K, lemma-path hits == { brute_44m_B32 pairs with y-x, y+x in S_K and W a K-th power }.
  C3  LOGB4 = 110 (full scale): planted (x, y) = lam (x0, y0), (x0, y0) every brute_44m_B32 pair, lam = 2^t mu^s,
      mu in {1, 2+w, 3+w, 4+w}; kept per K when y-x, y+x in S_K and W is a K-th power (independent tests); every one
      must be among the real full-scale lemma-path hits. Case tallies: K, mixed a- != a+, non-unit c-/c+.
  Mutants: noK5 (class 5 dropped), unitc (build_S with c = 1 only), samea (s1, s2 paired only within equal a).
Usage: python -I s56_44m.py  (cwd = checks2/)
"""
import sys, os, math, json, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import beal_44m as M
import mpmath
mpmath.mp.dps = 90
BEAL4 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def mul(x, y):
    a, b = x; c, d = y
    return (a*c - b*d, a*d + b*c - b*d)
def nrm(x): return x[0]*x[0] - x[0]*x[1] + x[1]*x[1]
def pw(x, e):
    r = (1, 0)
    for _ in range(e): r = mul(r, x)
    return r
U = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]

def iroot(n, k):
    if n < 2: return n
    lo, hi = 1, 1 << (n.bit_length() // k + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** k <= n: lo = mid
        else: hi = mid - 1
    return lo

def kth_root_mp(W, K):
    """Independent K-th root in Z[w]: exact integer norm root, then mpmath roots rounded to the lattice."""
    n = nrm(W)
    r = iroot(n, K)
    if r ** K != n: return None
    s3 = mpmath.sqrt(3)
    z = mpmath.mpc(mpmath.mpf(W[0]) - mpmath.mpf(W[1]) / 2, mpmath.mpf(W[1]) * s3 / 2)
    base = mpmath.root(z, K)
    for k in range(K):
        c = base * mpmath.expjpi(mpmath.mpf(2 * k) / K)
        bb = int(mpmath.nint(2 * c.imag / s3)); aa = int(mpmath.nint(c.real + mpmath.mpf(bb) / 2))
        if pw((aa, bb), K) == W: return (aa, bb)
    return None

def strip2(s):
    a = 0
    while s != (0, 0) and s[0] % 2 == 0 and s[1] % 2 == 0:
        s = (s[0] // 2, s[1] // 2); a += 1
    return a, s

CC = {}
def unit_times_kth(t, K):
    """t = eps c^K ? returns c or None (box scan over all c with N(c) = N(t)^(1/K))."""
    n = nrm(t); r = iroot(n, K)
    if r ** K != n: return None
    if r not in CC:
        R = int(math.isqrt(4 * r)) + 2
        CC[r] = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if nrm((a, b)) == r]
    for c in CC[r]:
        cK = pw(c, K)
        if any(mul(u, cK) == t for u in U): return c
    return None

def inS(s, K, lim2):
    if s == (0, 0) or nrm(s) ** 2 >= lim2: return None
    a, t = strip2(s)
    c = unit_times_kth(t, K)
    return None if c is None else (a, c)

def elements(X):
    R = int(math.isqrt(4 * X)) + 2
    return [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if (a, b) != (0, 0) and nrm((a, b)) < X]

def lemma_path(LOGB4, classes, build=M.build_S, samea=False):
    lim2 = 1 << (LOGB4 // 2 + 4)
    M.init(LOGB4)
    out = {}
    for K in classes:
        S = build(K, lim2)
        hits = []
        if samea:
            byA = {}
            for s in S: byA.setdefault(strip2(s)[0], []).append(s)
            for L in byA.values():
                hits += M.work((K, L, L))[1]
        else:
            hits = M.work((K, S, S))[1]
        out[K] = {(h[1], h[2]) for h in hits}
    return out

def main():
    t0 = time.time()
    CL = M.CLASSES
    # C1
    for LOGB4 in (40, 56):
        lim2 = 1 << (LOGB4 // 2 + 4)
        X = 1
        while X * X < lim2: X += 1
        E = elements(X)
        bad = []
        for K in CL:
            S = set(M.build_S(K, lim2))
            D = {s for s in E if inS(s, K, lim2) is not None}
            if S != D: bad.append((K, len(S), len(D), sorted(S - D)[:2], sorted(D - S)[:2]))
        print(f"C1 LOGB4={LOGB4}: elements {len(E)}, classes {len(CL)}, S_K == definition for all K: {not bad} {bad[:3]}  ({time.time()-t0:.0f}s)", flush=True)
    # C2
    br = json.load(open(os.path.join(BEAL4, 'brute_44m_B32.json')))
    lim2 = 1 << (32 // 2 + 4)
    LP = lemma_path(32, CL)
    allok = True; line = []
    for K in CL:
        exp = set()
        for x, y in br['all_pairs']:
            x, y = tuple(x), tuple(y)
            d, s = (y[0]-x[0], y[1]-x[1]), (y[0]+x[0], y[1]+x[1])
            if inS(d, K, lim2) and inS(s, K, lim2):
                W = tuple(u - v for u, v in zip(pw(y, 4), pw(x, 4)))
                if kth_root_mp(W, K): exp.add((x, y))
        ok = exp == LP[K]; allok &= ok
        if exp or LP[K]: line.append(f"{K}:{len(LP[K])}/{len(exp)}{'' if ok else '!'}")
    print(f"C2 LOGB4=32 lemma-path vs brute (found/expected per K, nonempty K only): {' '.join(line)}; all equal: {allok}", flush=True)
    # C3 planted at full scale
    LOGB4 = 110; B = 1 << LOGB4; lim2 = 1 << (LOGB4 // 2 + 4)
    mus = [(1, 0), (2, 1), (3, 1), (4, 1)]
    bases = {(tuple(x), tuple(y)) for x, y in br['all_pairs']}
    exp = {K: {} for K in CL}
    for x0, y0 in bases:
        for mu in mus:
            for s in range(0, 70 if mu != (1, 0) else 1):
                ms = pw(mu, s)
                if nrm(ms) ** 4 * max(nrm(x0), nrm(y0)) ** 4 >= B: break
                for t in range(0, 30):
                    lam = mul(ms, (1 << t, 0))
                    x, y = mul(lam, x0), mul(lam, y0)
                    if nrm(x) ** 4 >= B or nrm(y) ** 4 >= B: break
                    d, sm = (y[0]-x[0], y[1]-x[1]), (y[0]+x[0], y[1]+x[1])
                    W = tuple(u - v for u, v in zip(pw(y, 4), pw(x, 4)))
                    for K in CL:
                        A1 = inS(d, K, lim2); A2 = inS(sm, K, lim2)
                        if A1 and A2 and kth_root_mp(W, K):
                            exp[K][(x, y)] = (A1, A2)
    print(f"C3 planted candidates built ({time.time()-t0:.0f}s)", flush=True)
    tally = dict(total=0, mixed_a=0, nonunit_c=0, both_nonunit_c=0, mixed_a_and_nonunit_c=0, maxN4_log2=0.0)
    for K in CL:
        for (x, y), ((am, cm), (ap, cp)) in exp[K].items():
            tally['total'] += 1
            mixed = am != ap; nu = nrm(cm) > 1 or nrm(cp) > 1
            tally['mixed_a'] += mixed; tally['nonunit_c'] += nu
            tally['both_nonunit_c'] += nrm(cm) > 1 and nrm(cp) > 1
            tally['mixed_a_and_nonunit_c'] += mixed and nu
            tally['maxN4_log2'] = max(tally['maxN4_log2'], 4 * math.log2(max(nrm(x), nrm(y))))
    print("C3 planted per K: " + " ".join(f"{K}:{len(exp[K])}" for K in CL if exp[K]))
    print("C3 case tally: " + json.dumps(tally))
    def score(name, LP):
        tot = sum(len(exp[K]) for K in CL); miss = 0; per = []
        for K in CL:
            m = [k for k in exp[K] if k not in LP.get(K, set())]
            miss += len(m)
            if exp[K]: per.append(f"{K}:{len(exp[K])-len(m)}/{len(exp[K])}")
        print(f"[{name}] planted found {tot - miss}/{tot}; per K: {' '.join(per)}  ({time.time()-t0:.0f}s)", flush=True)
        return tot, miss
    res = {}
    res['C3'] = score("C3 real lemma path LOGB4=110", lemma_path(110, CL))
    res['mut_noK5'] = score("MUTANT noK5", lemma_path(110, [K for K in CL if K != 5]))
    orig = M.elements_list
    M.elements_list = lambda X: [(1, 0)]
    try:
        res['mut_unitc'] = score("MUTANT unitc (c = 1 only)", lemma_path(110, CL))
    finally:
        M.elements_list = orig
    res['mut_samea'] = score("MUTANT samea (pairs only within equal a)", lemma_path(110, CL, samea=True))
    json.dump(res, open('s56_44m_out.json', 'w'))
    print("DONE", time.strftime("%H:%M:%S"))

if __name__ == '__main__':
    main()
