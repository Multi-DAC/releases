"""S6 lemma-path check (lane bealcode fork, 2026-12-15). Runs beal_44p.work() -- the real lemma-driven generator
(classes K, deltas zeta^j eta^m (1+i)^a0, box from |s+-(delta)|, residue filter, exact square roots) -- on every
task of the full run (LOGN = 110), records which (K, j, m, a0) produced each hit, and checks:
  D1 planted controls: (x, y) = (lam*u1, lam*u2) for every ordered unit pair with W != 0 and lam = 2^t (all t with
     N(x)^4 < 2^110) or lam = mu^(K/gcd(K,2)) for mu in {2+w (N 3), 3+w (N 7), 4+w (N 13), 7+3w? (N 37)} where it fits.
     A = lam^2 (u1^2 + i u2^2) then has every non-(1+i) valuation = 0 mod K, so the lemma says the class-K
     generator must return it. Expected per K vs found per K (x, y up to sign).
  D2 coverage: counts of control hits with j != 0, m != 0, |m| >= 2, a0 != 0, non-unit G.
  Mutants (task filters = the enumeration loop missing those deltas; box shrink = rerun of work()):
     j0: only j = 0;  m0: only m = 0;  a00: only a0 = 0;  noK6: class 6 dropped;  box: lattice_disk(0.8 rho), K in {5,6,7}.
The task loop below is copied from beal_44p.main() (lines 'classes = ...' to 'tasks.append'); the delta count is
asserted equal to the full run's log (25412).
Usage: python -I s56_44p.py   (cwd = checks2/; writes s56_44p_out.json)
"""
import sys, os, math, json, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import beal_44p as P
from multiprocessing import Pool

LOGN = 110
UNITS = P.UNITS if hasattr(P, 'UNITS') else [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]

def tasks_for(LOGN, mutant=False):
    BA = 2.0 * 2.0 ** (LOGN / 4.0)
    classes = [5, 6, 7, 9] + [p for p in range(11, 68) if all(p % d for d in range(2, p))]
    tasks = []
    for K in classes:
        g = math.gcd(12, K)
        for j in range(g if K > 1 else 1):
            for m in (range(-((K - 1) // 2), K // 2 + 1) if K > 1 else [0]):
                for a0 in range(K if K > 1 else 1):
                    delta = P.kmul(P.kmul(P.kpow(P.ZETA, j), P.kpow(P.ETA, m)), P.kpow(P.ONEI, a0))
                    tasks.append((K, delta, BA, (j, m, a0), mutant))
    return tasks

def run_task(task):
    t, c, h = P.work(task)
    return task[0], task[3], [(K, x, y, W) for K, x, y, W in h]

SHRINK = {}
def run_task_shrunk(task):
    orig = P.lattice_disk
    P.lattice_disk = lambda rho: orig(rho * 0.8)
    try:
        return run_task(task)
    finally:
        P.lattice_disk = orig

def canon(x): return min(tuple(x), (-x[0], -x[1]))

def controls(LOGN):
    B = 1 << LOGN
    classes = [5, 6, 7, 9] + [p for p in range(11, 68) if all(p % d for d in range(2, p))]
    upairs = [(u1, u2) for u1 in UNITS for u2 in UNITS
              if P.eadd(P.epow(u1, 4), P.epow(u2, 4)) != (0, 0)]
    mus = [(2, -1 + 0) if False else (2, 1), (3, 1), (4, 1), (7, 3)]   # norms 3, 7, 13, 37
    mus = [mu for mu in mus]
    exp = {K: {} for K in classes}
    for K in classes:
        lams = []
        t = 0
        while (4 ** t) ** 4 < B:
            lams.append((('2^', t), P.epow((2, 0), t))); t += 1
        e = K // math.gcd(K, 2)
        for mu in mus:
            lam = P.epow(mu, e)
            if P.enorm(lam) ** 4 < B:
                lams.append((('mu', mu, e), lam))
                lam2 = P.emul(lam, (2, 0))
                if P.enorm(lam2) ** 4 < B:
                    lams.append((('2mu', mu, e), lam2))
        for tag, lam in lams:
            for u1, u2 in upairs:
                x, y = P.emul(lam, u1), P.emul(lam, u2)
                exp[K][(canon(x), canon(y))] = tag
    return exp

def main():
    t0 = time.time()
    tasks = tasks_for(LOGN)
    print(f"deltas {len(tasks)} (full-run log: 25412) equal: {len(tasks) == 25412}", flush=True)
    assert len(tasks) == 25412
    with Pool(18) as pool:
        res = pool.map(run_task, tasks, chunksize=4)
    print(f"generator run {time.time()-t0:.1f}s", flush=True)
    exp = controls(LOGN)
    found = {}   # (K, key) -> list of (j, m, a0)
    for K, jma, hits in res:
        for _, x, y, W in hits:
            found.setdefault((K, (canon(x), canon(y))), []).append(jma)
    def check(name, keep):
        tot_exp = tot_miss = 0; perK = []
        for K in sorted(exp):
            e = exp[K]
            miss = [k for k in e if not any(keep(K, jma) for jma in found.get((K, k), []))]
            tot_exp += len(e); tot_miss += len(miss)
            perK.append(f"{K}:{len(e)-len(miss)}/{len(e)}")
        print(f"[{name}] planted controls found {tot_exp - tot_miss}/{tot_exp}; per K found/expected: " + " ".join(perK), flush=True)
        return tot_exp, tot_miss
    out = {}
    out['D1'] = check("D1 real generator", lambda K, jma: True)
    # coverage of control hits
    cov = dict(j_nonzero=0, m_nonzero=0, m_abs_ge2=0, a0_nonzero=0, nonunit_G_lam2t_ge_K=0, total=0)
    jmaK = {}
    for K in exp:
        for k, tag in exp[K].items():
            for jma in found.get((K, k), []):
                j, m, a0 = jma
                cov['total'] += 1
                cov['j_nonzero'] += j != 0; cov['m_nonzero'] += m != 0; cov['m_abs_ge2'] += abs(m) >= 2
                cov['a0_nonzero'] += a0 != 0
                jmaK.setdefault(K, set()).add(jma)
    print("D2 coverage of control hits (j, m, a0): " + json.dumps(cov))
    print("D2 distinct (j,m,a0) used per K: " + " ".join(f"{K}:{len(v)}" for K, v in sorted(jmaK.items())))
    print("D2 max |m| among control hits per K: " + " ".join(f"{K}:{max(abs(m) for j, m, a in v)}" for K, v in sorted(jmaK.items())))
    # also: non-control generator hits are all genuine A = delta G^K by construction; report totals
    tot_hits = sum(len(h) for _, _, h in res)
    print(f"generator hits total {tot_hits}, distinct (K, x, y) {len(found)}")
    out['mut_j0'] = check("MUTANT j0 (only j = 0)", lambda K, jma: jma[0] == 0)
    out['mut_m0'] = check("MUTANT m0 (only m = 0)", lambda K, jma: jma[1] == 0)
    out['mut_a00'] = check("MUTANT a00 (only a0 = 0)", lambda K, jma: jma[2] == 0)
    out['mut_noK6'] = check("MUTANT noK6 (class 6 dropped)", lambda K, jma: K != 6)
    # box-shrink mutant: rerun work() with lattice_disk(0.8 rho) for K in {5, 6, 7}
    t1 = time.time()
    sub = [t for t in tasks if t[0] in (5, 6, 7)]
    with Pool(18) as pool:
        res2 = pool.map(run_task_shrunk, sub, chunksize=2)
    found2 = set()
    for K, jma, hits in res2:
        for _, x, y, W in hits:
            found2.add((K, (canon(x), canon(y))))
    for K in (5, 6, 7):
        e = exp[K]; miss = [k for k in e if (K, k) not in found2]
        print(f"[MUTANT box 0.8 rho] K={K}: planted found {len(e)-len(miss)}/{len(e)}  ({time.time()-t1:.0f}s)")
        out[f'mut_box_K{K}'] = (len(e), len(miss))
    json.dump({k: list(v) for k, v in out.items()}, open('s56_44p_out.json', 'w'))
    print("DONE", time.strftime("%H:%M:%S"))

if __name__ == '__main__':
    main()
