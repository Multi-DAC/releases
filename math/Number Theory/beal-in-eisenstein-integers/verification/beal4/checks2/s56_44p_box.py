"""S6 box check for deltas with |m| >= 2 (no hit of the real run uses one, so solution controls cannot reach them).
(lane bealcode fork, 2026-12-15)
  F1  For chosen tasks (K, j, m, a0) with |m| = max, run beal_44p.work() with the residue filter off (PRIMES = []) and
      record every G it passes to kpow(G, K) (= its box candidates). Independent set: every G = (alpha, beta),
      alpha, beta in Z[w] with |alpha^|, |beta^| <= (R+ + R-)/2 + 2 (own integer loops), such that the EXACT
      A = delta G^K has |s+(A)| < BA and |s-(A)| < BA (mpmath 60 digits on A's integer coordinates; float only as a
      prefilter with 1% slack). Must be a subset of the recorded set. LOGN = 60 (box small enough to scan in 4D).
  Mutant: lattice_disk(0.9 rho) -> independent set no longer covered.
Usage: python -I s56_44p_box.py [LOGN [K,K,...]]  (cwd = checks2/; default 60 5,7,9,11)
"""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import beal_44p as P
import numpy as np
import mpmath
mpmath.mp.dps = 60
S3 = mpmath.sqrt(3)

def emb_exact(X):
    (a, b), (c, d) = X
    al = mpmath.mpc(a - mpmath.mpf(b) / 2, b * S3 / 2); be = mpmath.mpc(c - mpmath.mpf(d) / 2, d * S3 / 2)
    return abs(al + 1j * be), abs(al - 1j * be)

def run(task, shrink=None):
    rec = []
    okp, oke, ok_l, okpr = P.kpow, P.exact_root, P.lattice_disk, P.PRIMES
    K = task[0]
    P.kpow = lambda X, e: (rec.append(X) if e == K else None) or okp(X, e)
    P.exact_root = lambda v, e: None
    P.PRIMES = []
    if shrink: P.lattice_disk = lambda rho: ok_l(rho * shrink)
    try:
        total, ncand, hits = P.work(task)
    finally:
        P.kpow, P.exact_root, P.lattice_disk, P.PRIMES = okp, oke, ok_l, okpr
    return total, ncand, set(rec)

def independent(task):
    K, delta, BA, (j, m, a0), _ = task
    ez, ee, ei = P.emb(P.ZETA), P.emb(P.ETA), P.emb(P.ONEI)
    sp = abs(ez[0]**j * ee[0]**m * ei[0]**a0); sm = abs(ez[1]**j * ee[1]**m * ei[1]**a0)
    Rp = (BA / sp) ** (1 / K); Rm = (BA / sm) ** (1 / K)
    rho = (Rp + Rm) / 2 + 2
    R = int(2 * rho / math.sqrt(3)) + 3
    els = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if abs(complex(a - b / 2, b * math.sqrt(3) / 2)) <= rho]
    c = np.array([complex(a - b / 2, b * math.sqrt(3) / 2) for a, b in els])
    out = set(); near = 0
    for i, al in enumerate(c):
        p = np.abs(al + 1j * c); q = np.abs(al - 1j * c)
        ok = np.nonzero((p ** K * sp < BA * 1.01) & (q ** K * sm < BA * 1.01))[0]
        for t in ok:
            G = (els[i], els[t])
            if G == ((0, 0), (0, 0)): continue
            near += 1
            A = P.kmul(delta, P.kpow(G, K))
            e1, e2 = emb_exact(A)
            if e1 < BA and e2 < BA: out.add(G)
    return out, len(els), near

def main():
    t0 = time.time()
    from s56_44p import tasks_for
    LOGN = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    KS = [int(k) for k in sys.argv[2].split(",")] if len(sys.argv) > 2 else [5, 7, 9, 11]
    tasks = tasks_for(LOGN)
    print(f"LOGN {LOGN}, classes {KS}")
    pick = []
    for K in KS:
        mmax = max(abs(t[3][1]) for t in tasks if t[0] == K)
        for t in tasks:
            j, m, a0 = t[3]
            if t[0] == K and abs(m) == mmax and a0 in (0, K - 1) and j == max(tt[3][0] for tt in tasks if tt[0] == K):
                pick.append(t)
    allok = True
    for t in pick:
        ind, nel, near = independent(t)
        total, ncand, rec = run(t)
        ok = ind <= rec; allok &= ok
        _, _, rec2 = run(t, shrink=0.9)
        print(f"K={t[0]} (j,m,a0)={t[3]}: independent G {len(ind)} (scan {nel}^2, near {near}); work() box candidates {len(rec)} "
              f"(ncand {ncand}); independent subset of work: {ok}; MUTANT 0.9 rho covers: {ind <= rec2} "
              f"(missing {len(ind - rec2)})  {time.time()-t0:.0f}s", flush=True)
    print(f"F1 all tasks covered: {allok}")
    print("DONE", time.strftime("%H:%M:%S"))

if __name__ == '__main__':
    main()
