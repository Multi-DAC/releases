"""S5 full-scale independent re-implementation (lane bealcode fork, 2026-12-15).
  C0  M.CLASSES == {4, 6, 9} u primes 5..67 (hard-coded here; a dropped class would otherwise pass C1 of s56_44m.py).
  C4  LOGB4 = 110: own S_K (own element enumeration, own units, own 2-powers), own pairing (every ordered s1, s2 with
      x = (s2-s1)/2, y = (s1+s2)/2 integral, x, y != 0, N(x)^4, N(y)^4 < 2^110, W != 0), own K-th power test
      (exact integer norm root, mpmath 90-digit roots, exact powering). Compared per K with the real lemma path
      (beal_44m.build_S + work()): hit sets (x, y) equal? Case tally of the hits (mixed a, non-unit c).
  C5  enumeration: beal_44m.work() with exact_root replaced by accept-all returns its tested pairs; per K they must equal
      the own pairing set. Mutant samea (pairs only within equal a) must lose the mixed-a pairs.
Usage: python -I s56_44m_full.py  (cwd = checks2/)
"""
import sys, os, math, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import beal_44m as M
from s56_44m import mul, nrm, pw, U, iroot, kth_root_mp, strip2, inS, lemma_path

def own_S(K, lim2):
    out = set()
    a = 0
    while (4 ** a) ** 2 < lim2:
        # c with N(c)^(2K) * 16^a < lim2
        X = 1
        while (X ** K * 4 ** a) ** 2 < lim2: X += 1          # X = first norm that fails
        R = int(math.isqrt(4 * X)) + 2
        for p in range(-R, R + 1):
            for q in range(-R, R + 1):
                c = (p, q)
                if c == (0, 0) or nrm(c) >= X: continue
                s0 = mul((2 ** a, 0), pw(c, K))
                if nrm(s0) ** 2 < lim2:
                    for u in U: out.add(mul(u, s0))
        a += 1
    return out

def own_pairs(S, B4):
    S = list(S); out = []
    for s1 in S:
        for s2 in S:
            dx, dy = s2[0] - s1[0], s2[1] - s1[1]
            if dx % 2 or dy % 2: continue
            x = (dx // 2, dy // 2); y = ((s1[0] + s2[0]) // 2, (s1[1] + s2[1]) // 2)
            if x == (0, 0) or y == (0, 0): continue
            if nrm(x) ** 4 >= B4 or nrm(y) ** 4 >= B4: continue
            out.append((x, y))
    return out

def main():
    t0 = time.time()
    expect = [4, 6, 9] + [p for p in range(5, 68) if all(p % d for d in range(2, p))]
    print(f"C0 M.CLASSES == {{4,6,9}} u primes 5..67: {sorted(M.CLASSES) == sorted(expect)} ({len(M.CLASSES)} classes)")
    LOGB4 = 110; B4 = 1 << LOGB4; lim2 = 1 << (LOGB4 // 2 + 4)
    LP = lemma_path(LOGB4, M.CLASSES)
    allok = True; line = []; tally = dict(hits=0, mixed_a=0, nonunit_c=0); pairs_tot = 0; mixed_pairs = 0
    ownpairs = {}
    for K in M.CLASSES:
        S = own_S(K, lim2)
        Sreal = set(M.build_S(K, lim2))
        prs = own_pairs(S, B4); ownpairs[K] = set(prs); pairs_tot += len(prs)
        hits = set()
        for x, y in prs:
            W = tuple(u - v for u, v in zip(pw(y, 4), pw(x, 4)))
            if W == (0, 0): continue
            n = nrm(W); r = iroot(n, K)
            if r ** K != n: continue
            if kth_root_mp(W, K): hits.add((x, y))
        for x, y in prs:
            if strip2((y[0]-x[0], y[1]-x[1]))[0] != strip2((y[0]+x[0], y[1]+x[1]))[0]: mixed_pairs += 1
        for x, y in hits:
            A1 = inS((y[0]-x[0], y[1]-x[1]), K, lim2); A2 = inS((y[0]+x[0], y[1]+x[1]), K, lim2)
            tally['hits'] += 1; tally['mixed_a'] += A1[0] != A2[0]; tally['nonunit_c'] += nrm(A1[1]) > 1 or nrm(A2[1]) > 1
        ok = hits == LP[K] and S == Sreal; allok &= ok
        line.append(f"{K}:|S|{len(S)} hits {len(LP[K])}/{len(hits)}{'' if ok else '!'}")
        print(f"  K={K} done {time.time()-t0:.0f}s", flush=True)
    print(f"C4 LOGB4=110 own vs lemma path (|S_K| equal and hit sets equal): {allok}; own pairs {pairs_tot} (log: tested 1536000), mixed-a pairs {mixed_pairs}")
    print("C4 per K: " + " ".join(line))
    print("C4 hit case tally: " + json.dumps(tally))
    # C5 enumeration via accept-all exact_root
    orig = M.exact_root
    M.exact_root = lambda W, K: (1, 0)
    try:
        for name, samea in (("C5 real work() enumeration", False), ("MUTANT samea", True)):
            got = lemma_path(LOGB4, M.CLASSES, samea=samea)
            okK = []; lost = 0
            for K in M.CLASSES:
                expK = {p for p in ownpairs[K] if tuple(u - v for u, v in zip(pw(p[1], 4), pw(p[0], 4))) != (0, 0)}
                okK.append(got[K] == expK); lost += len(expK - got[K])
            print(f"[{name}] tested-pair sets equal own pairing for all K: {all(okK)}; pairs missing {lost}  ({time.time()-t0:.0f}s)", flush=True)
    finally:
        M.exact_root = orig
    print("DONE", time.strftime("%H:%M:%S"))

if __name__ == '__main__':
    main()
