"""Lane s1to7 (2026-12-15): S6 box for K = 5 at LOGN = 110, every K = 5 task (j = 0, m = -2..2, a0 = 0..4),
compared with an exact count. CPU only.

work side:  beal_44p.work() unchanged, with PRIMES cut to its first prime and that prime's QR table set all-False, so
            every G in the box is counted in work()'s returned `total` (l.209) and the residue loop rejects them all
            (no candidate list in memory). `total` includes G = 0 (lattice_disk includes 0).
exact side: my own enumeration of all G = (alpha, beta), alpha, beta in Z[w] with |alpha^|, |beta^| <= rho' (rho' =
            1.01 x the half-sum of my own radii, lattice points from integer norms, math.isqrt), then the condition
            |s+-(delta G^K)|^2 < 2^57. Decided by floats when the float ratio is outside [1 - 1e-6, 1 + 1e-6]; inside that
            shell, exactly in integers: A * conj(A) = u + v sqrt3 and u +- v sqrt3 < 2^57 (see s6_m2_plant.py).
            G = 0 counted as inside (A = 0), as in work().
Pass: the two counts are equal for every task. Mutant: work() with l.194 R+ factor (1 + 1e-9) -> (1 - 1e-4) must give a smaller count.
Usage: python -I s6_box5.py [tasks: all | j,m,a0;...] [--mut]
"""
import sys, os, math, time, json
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
import numpy as np
from multiprocessing import Pool
import beal_44p as M
from s6_m2_plant import uv, lt_exact, N57, delta_of

K = 5
LOGN = 110
BA = 2.0 * 2.0 ** (LOGN / 4.0)
S3 = math.sqrt(3.0)

def own_disk(rho):
    """All a + b w with |a + b w| <= rho, i.e. a^2 - ab + b^2 <= rho^2, by integer norms."""
    Nmax = int(math.floor(rho * rho)) + 1
    A, B = [], []
    bmax = math.isqrt(4 * Nmax // 3) + 1
    for b in range(-bmax, bmax + 1):
        disc = 4 * Nmax - 3 * b * b          # (2a - b)^2 <= disc
        if disc < 0: continue
        r = math.isqrt(disc)
        for a in range((b - r) // 2 - 1, (b + r) // 2 + 2):
            if a * a - a * b + b * b <= Nmax:
                A.append(a); B.append(b)
    return np.array(A, dtype=np.int64), np.array(B, dtype=np.int64)

def exact_count(jma):
    j, m, a0 = jma
    delta = delta_of(j, m, a0)
    th = [2 * math.pi / 3, ]  # w -> e^(2 pi i / 3)
    wc = complex(-0.5, S3 / 2)
    zp, zm = complex(math.cos(math.pi / 6), math.sin(math.pi / 6)), complex(math.cos(7 * math.pi / 6), math.sin(7 * math.pi / 6))
    # |s+(eta)| = 2cos(pi/12), |s-(eta)| = 2sin(pi/12), |s(1+i)| = sqrt2, |s(zeta)| = 1
    dp = (2 * math.cos(math.pi / 12)) ** m * 2 ** (a0 / 2); dm = (2 * math.sin(math.pi / 12)) ** m * 2 ** (a0 / 2)
    Rp, Rm = (BA / dp) ** (1 / K), (BA / dm) ** (1 / K)
    rho = 1.01 * (Rp + Rm) / 2
    la, lb = own_disk(rho)
    lc = la + lb * wc
    n = len(la)
    inside, shell, exact_in, boundary = 0, 0, 0, 0
    step = max(1, 3_000_000 // n)
    for lo in range(0, n, step):
        ac = lc[lo:lo + step, None]; bc = lc[None, :]
        rp = (np.abs(ac + 1j * bc) / Rp) ** K; rm = (np.abs(ac - 1j * bc) / Rm) ** K   # = |s+-(A)| / BA
        sure = (rp < 1 - 1e-6) & (rm < 1 - 1e-6)
        maybe = (rp < 1 + 1e-6) & (rm < 1 + 1e-6) & ~sure
        inside += int(sure.sum())
        ii, jj = np.nonzero(maybe)
        for i, jx in zip((ii + lo).tolist(), jj.tolist()):
            shell += 1
            G = ((int(la[i]), int(lb[i])), (int(la[jx]), int(lb[jx])))
            if G == ((0, 0), (0, 0)): exact_in += 1; continue
            A = M.kmul(delta, M.kpow(G, K))
            u, v = uv(A)
            if lt_exact(u, v, 1, N57) and lt_exact(u, v, -1, N57): exact_in += 1
            elif (lt_exact(u, v, 1, N57) or (v == 0 and u == N57)) and (lt_exact(u, v, -1, N57) or (v == 0 and u == N57)):
                boundary += 1     # closed but not open: some |s(A)|^2 = 2^57 exactly (u + v sqrt3 = N only if v = 0)
    # edge of my enumeration: every inside G has |alpha^|,|beta^| <= (Rp+Rm)/2 < rho, so the scan is complete
    return inside + exact_in, shell, n, boundary

def work_count(jma, shrink=None):
    j, m, a0 = jma
    delta = delta_of(j, m, a0)
    q, r, s = M.PRIMES[0]
    mod = M
    if shrink:   # mutant: beal_44p l.194 rewritten in memory, R+ multiplied by (1 - 1e-4) instead of (1 + 1e-9)
        from s6_m2_plant import SRC
        import types
        L194 = "    Rp = (BA / abs(sp)) ** (1.0 / K) * (1 + 1e-9)"
        assert SRC.count(L194) == 1
        mod = types.ModuleType('beal_44p_rshrink'); mod.__file__ = M.__file__
        exec(compile(SRC.replace(L194, "    Rp = (BA / abs(sp)) ** (1.0 / K) * (1 - 1e-4)"), M.__file__, 'exec'), mod.__dict__)
    mod.PRIMES = [(q, r, s)]; mod.QR = {q: np.zeros(q, dtype=bool)}
    try:
        total, ncand, hits = mod.work((K, delta, BA, (j, m, a0), False))
    finally:
        if mod is M:
            import importlib; importlib.reload(M)
    assert ncand == 0
    return total

def one(args):
    jma, mut = args
    t0 = time.time()
    ex, shell, n, bd = exact_count(jma)
    t1 = time.time()
    wk = work_count(jma)
    t2 = time.time()
    mu = work_count(jma, True) if mut else None
    return jma, ex, shell, n, bd, wk, mu, t1 - t0, t2 - t1

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    mut = '--mut' in sys.argv
    if not args or args[0] == 'all':
        tasks = [(0, m, a0) for m in range(-2, 3) for a0 in range(5)]
    else:
        tasks = [tuple(int(x) for x in t.split(',')) for t in args[0].split(';')]
    workers = int(sys.argv[sys.argv.index('--workers') + 1]) if '--workers' in sys.argv else 8
    t0 = time.time()
    rows = []
    with Pool(workers) as pool:
        for jma, ex, shell, n, bd, wk, mu, te, tw in pool.imap_unordered(one, [(t, mut) for t in tasks]):
            ok = wk in (ex, ex + bd)
            print(f"K=5 (j,m,a0)={jma}: exact open {ex}, on the boundary {bd} (shell {shell}, disk {n}); work() box {wk}; "
                  f"work == open {wk == ex}, work == closed {wk == ex + bd}"
                  + (f"; MUTANT R+ x (1-1e-4): {mu}, >= open {mu >= ex}" if mut else '') + f"  (exact {te:.0f}s, work {tw:.0f}s)", flush=True)
            rows.append(dict(jma=jma, exact=ex, shell=shell, boundary=bd, work=wk, mut=mu, equal=ok))
    print(f"SUMMARY K=5 tasks {len(rows)}, work() count equals the open or the closed exact count on all: {all(r['equal'] for r in rows)}, "
          f"boundary G total {sum(r['boundary'] for r in rows)}, total G (open) {sum(r['exact'] for r in rows)}"
          + (f", mutant count >= open count on {sum(r['mut'] >= r['exact'] for r in rows)} of {len(rows)}" if mut else '') + f"; {time.time()-t0:.0f}s")
    json.dump(rows, open(os.path.join(HERE, 's6_box5_out.json'), 'w'))

if __name__ == '__main__':
    main()
