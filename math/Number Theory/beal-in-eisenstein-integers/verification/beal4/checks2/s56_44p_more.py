"""S6 lemma path, second part (lane bealcode fork, 2026-12-15).
  E1  LOGN = 32: per K, the coprime pairs the real generator (beal_44p.work over every delta of class K) returns ==
      { coprime (x, y), N(x)^4, N(y)^4 < 2^32 : W = x^4 + y^4, W / 2^v2(W) = unit * K-th power } (own code; this is
      the lemma's claim: for coprime x, y every odd prime P of Z[zeta12] has v_P(A) = v_P(W) or 0, so A is in
      U_delta delta G^K iff the odd part of W is a unit times a K-th power).  Mutant: j0 / m0 / a00 / noK6 task filters.
  E2  LOGN = 110: real generator hits whose delta has |m| >= 2 (from the full task list); each such (x0, y0) scaled by
      lam = mu^(K/gcd(K,2)) (N(mu) in {3, 7, 13}) keeps its delta class (lam^2 is a K-th power in O) and must be found
      again when it fits under 2^110; mutant m in {-1, 0, 1} loses them.
Usage: python -I s56_44p_more.py   (cwd = checks2/)
"""
import sys, os, math, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import beal_44p as P
from multiprocessing import Pool
from s56_44p import tasks_for, run_task, canon
from s56_44m import mul, nrm, pw, U, strip2, unit_times_kth

def own_gcd(x, y):
    while y != (0, 0):
        c, d = y; n = nrm(y)
        num = mul(x, (c - d, -d))
        q = ((2*num[0] + n) // (2*n), (2*num[1] + n) // (2*n))
        qy = mul(q, y)
        x, y = y, (x[0] - qy[0], x[1] - qy[1])
    return x

def main():
    t0 = time.time()
    LOGN = 32; B = 1 << LOGN
    tasks = tasks_for(LOGN)
    with Pool(18) as pool:
        res = pool.map(run_task, tasks, chunksize=8)
    found = {}
    for K, jma, hits in res:
        for _, x, y, W in hits:
            if nrm(own_gcd(x, y)) == 1:
                found.setdefault(K, {}).setdefault((canon(x), canon(y)), []).append(jma)
    R = int(B ** (1 / 8) * 1.3) + 3
    E = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if (a, b) != (0, 0) and nrm((a, b)) ** 4 < B]
    classes = sorted({t[0] for t in tasks})
    exp = {K: set() for K in classes}
    for x in E:
        for y in E:
            W = tuple(u + v for u, v in zip(pw(x, 4), pw(y, 4)))
            if W == (0, 0): continue
            a, Wo = strip2(W)
            ks = [K for K in classes if unit_times_kth(Wo, K) is not None]
            if ks and nrm(own_gcd(x, y)) == 1:
                for K in ks: exp[K].add((canon(x), canon(y)))
    print(f"E1 LOGN=32: elements {len(E)}, ordered pairs {len(E)**2}  ({time.time()-t0:.0f}s)")
    def score(name, keep):
        ok = True; per = []; tot = 0; got_t = 0
        for K in classes:
            g = {k for k, l in found.get(K, {}).items() if any(keep(K, j) for j in l)}
            per.append(f"{K}:{len(g)}/{len(exp[K])}" + ("" if g == exp[K] else "!"))
            ok &= g == exp[K]; tot += len(exp[K]); got_t += len(g & exp[K])
        print(f"[{name}] coprime sets equal for every K: {ok}; found {got_t}/{tot}; per K found/expected: {' '.join(per)}", flush=True)
    score("E1 real generator", lambda K, j: True)
    score("MUTANT j0", lambda K, j: j[0] == 0)
    score("MUTANT m0", lambda K, j: j[1] == 0)
    score("MUTANT a00", lambda K, j: j[2] == 0)
    score("MUTANT noK6", lambda K, j: K != 6)
    jcount = {}
    for K, d in found.items():
        for k, l in d.items():
            for j, m, a0 in l:
                jcount['j!=0'] = jcount.get('j!=0', 0) + (j != 0); jcount['m!=0'] = jcount.get('m!=0', 0) + (m != 0)
                jcount['|m|>=2'] = jcount.get('|m|>=2', 0) + (abs(m) >= 2); jcount['a0!=0'] = jcount.get('a0!=0', 0) + (a0 != 0)
    print("E1 coprime hits by delta parts: " + json.dumps(jcount))
    # E2
    LOGN = 110; B = 1 << LOGN
    tasks = tasks_for(LOGN)
    with Pool(18) as pool:
        res = pool.map(run_task, tasks, chunksize=4)
    hitjma = {}
    for K, jma, hits in res:
        for _, x, y, W in hits:
            hitjma.setdefault((K, canon(x), canon(y)), []).append(jma)
    m2 = [(K, x, y, l) for (K, x, y), l in hitjma.items() if any(abs(j[1]) >= 2 for j in l)]
    print(f"E2 LOGN=110: generator hits (K, x, y) with a |m| >= 2 delta: {len(m2)}; K values {sorted({h[0] for h in m2})}; "
          f"max |m| {max([abs(j[1]) for h in m2 for j in h[3]] or [0])}  ({time.time()-t0:.0f}s)")
    planted = []
    for K, x0, y0, l in m2:
        e = K // math.gcd(K, 2)
        for mu in [(2, 1), (3, 1), (4, 1)]:
            lam = pw(mu, e)
            x, y = mul(lam, x0), mul(lam, y0)
            if nrm(x) ** 4 < B and nrm(y) ** 4 < B:
                planted.append((K, canon(x), canon(y), [j for j in l if abs(j[1]) >= 2]))
    pk = {}
    for K, x, y, l in planted: pk[K] = pk.get(K, 0) + 1
    def sc(name, keep):
        miss = [p for p in planted if not any(keep(j) for j in hitjma.get((p[0], p[1], p[2]), []))]
        print(f"[{name}] planted scaled |m|>=2 pairs found {len(planted)-len(miss)}/{len(planted)}; per K {pk}", flush=True)
    sc("E2 real generator", lambda j: True)
    sc("MUTANT m in {-1,0,1}", lambda j: abs(j[1]) <= 1)
    print("DONE", time.strftime("%H:%M:%S"))

if __name__ == '__main__':
    main()
