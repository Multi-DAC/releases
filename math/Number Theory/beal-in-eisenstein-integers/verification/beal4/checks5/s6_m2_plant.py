"""Lane s1to7 (2026-12-15): S6 planted controls on deltas with |m| >= 2, at LOGN = 110, CPU only.

No pair (x, y) with A = x^2 + i y^2 of class K and |m| >= 2 is known (see REPORT.md, item 3), so these controls are
planted at the level of G, not of (x, y):
  * For a task (K, j, m, a0) a planted G is a lattice element with A = delta G^K exactly inside the bound
    (|s+-(A)|^2 < 2^57, decided in integers: A * conj(A) = u + v sqrt3, test u +- v sqrt3 < 2^57 exactly), chosen
    as the inside element closest to the s+ edge (or the s- edge) among a 5^4 neighbourhood of a target point.
  * beal_44p.main() runs UNCHANGED at LOGN 110: its own class list, its own m-loop (l.264), its own delta (l.267),
    work()'s float radii, lattice_disk, 4D box test and residue arithmetic including kimg(delta). Only two things are
    swapped: Pool -> a serial stub that runs just the planted task (recording every task main() builds), and the
    quadratic-residue tables QR[q] -> tables accepting only the planted A's residues alpha_A(r), beta_A(r) mod q
    (so survivors are the planted G and rare collisions). kpow is wrapped to record each candidate G passed to
    kpow(G, K) at l.229. Found = the planted G is among the recorded candidates.
Mutants (source of beal_44p rewritten in memory, exec'd as a fresh module):
  skipm: l.264 m-range without the task's m;   dwrong: l.215 kimg(delta) -> kimg(delta * eta) (filter uses m+1).
Usage: python -I s6_m2_plant.py [Klist] [--mut]   (cwd = checks5/)
"""
import sys, os, math, time, types, random, json
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import numpy as np

SRC = open(os.path.join(ROOT, 'beal_44p.py'), encoding='utf-8').read()
L264 = "            for m in (range(-((K - 1) // 2), K // 2 + 1) if K > 1 else [0]):"
L215 = "            dp, dm = kimg(delta, q, r, s)"
assert SRC.count(L264) == 1 and SRC.count(L215) == 1

def load(variant=None, skip_m=None):
    src = SRC
    if variant == 'skipm':
        src = src.replace(L264, "            for m in ([mm for mm in range(-((K - 1) // 2), K // 2 + 1) if mm != %d] if K > 1 else [0]):" % skip_m)
    elif variant == 'dwrong':
        src = src.replace(L215, "            dp, dm = kimg(kmul(delta, ETA), q, r, s)")
    mod = types.ModuleType('beal_44p_' + str(variant))
    mod.__file__ = os.path.join(ROOT, 'beal_44p.py')
    exec(compile(src, mod.__file__, 'exec'), mod.__dict__)
    return mod

M0 = load()            # used only for exact arithmetic helpers (kmul/kpow are exact integer code)

def conjO(X):
    (a, b) = X
    c = lambda x: (x[0] - x[1], -x[1])
    cb = c(b)
    return (c(a), (-cb[0], -cb[1]))

def uv(A):
    """A * conj(A) = u + v*sqrt3 with sqrt3 = zeta + zeta^-1 = ((0,0),(-1,-2))."""
    c = M0.kmul(A, conjO(A))
    (c0, c1), (c2, c3) = c
    assert c1 == 0 and c3 == 2 * c2, c
    return c0, -c2

def lt_exact(u, v, sgn, N):
    """u + sgn*v*sqrt3 < N exactly."""
    w = sgn * v; d = N - u
    if w >= 0: return d > 0 and 3 * w * w < d * d
    return d >= 0 or 3 * w * w > d * d

N57 = 1 << 57
def inside(A):
    u, v = uv(A)
    return lt_exact(u, v, 1, N57) and lt_exact(u, v, -1, N57), (u + v * math.sqrt(3)) / N57, (u - v * math.sqrt(3)) / N57

def to_lattice(z):
    b = round(2 * z.imag / math.sqrt(3)); a = round(z.real + b / 2)
    return (a, b)

def delta_of(j, m, a0):
    return M0.kmul(M0.kmul(M0.kpow(M0.ZETA, j), M0.kpow(M0.ETA, m)), M0.kpow(M0.ONEI, a0))

def plant(K, j, m, a0, side, rng):
    delta = delta_of(j, m, a0)
    BA = 2.0 * 2.0 ** 27.5
    ez, ee, ei = M0.emb(M0.ZETA), M0.emb(M0.ETA), M0.emb(M0.ONEI)
    sp = abs(ez[0])**j * abs(ee[0])**m * abs(ei[0])**a0; sm = abs(ez[1])**j * abs(ee[1])**m * abs(ei[1])**a0
    Rp, Rm = (BA / sp) ** (1 / K), (BA / sm) ** (1 / K)
    best = None
    for _ in range(4):
        th = rng.uniform(0, 2 * math.pi)
        if side == '+': tp, tm = 0.999 * Rp * complex(math.cos(th), math.sin(th)), 0.3 * Rm * complex(math.cos(-th), math.sin(-th))
        else: tp, tm = 0.3 * Rp * complex(math.cos(th), math.sin(th)), 0.999 * Rm * complex(math.cos(-th), math.sin(-th))
        al0, be0 = to_lattice((tp + tm) / 2), to_lattice((tp - tm) / 2j)
        for da in range(-2, 3):
            for db in range(-2, 3):
                for dc in range(-2, 3):
                    for dd in range(-2, 3):
                        G = ((al0[0] + da, al0[1] + db), (be0[0] + dc, be0[1] + dd))
                        if G == ((0, 0), (0, 0)): continue
                        A = M0.kmul(delta, M0.kpow(G, K))
                        if A[0] == (0, 0) or A[1] == (0, 0): continue
                        ok, rp, rm = inside(A)
                        if not ok: continue
                        score = rp if side == '+' else rm
                        if best is None or score > best[0]: best = (score, G, A, rp, rm)
    return delta, best

class StubPool:
    def __init__(self, sel, rec): self.sel, self.rec = sel, rec
    def __enter__(self): return self
    def __exit__(self, *a): return False
    def imap_unordered(self, f, tasks, chunksize=1):
        tasks = list(tasks)
        self.rec['ntasks'] = len(tasks)
        self.rec['m_by_K'] = {}
        for t in tasks: self.rec['m_by_K'].setdefault(t[0], set()).add(t[3][1])
        for t in tasks:
            if (t[0], t[3]) == self.sel:
                self.rec['delta_main'] = t[1]
                yield f(t)

def run(mod, K, jma, G, A):
    rec = {}
    mod.Pool = lambda workers: StubPool((K, jma), rec)
    qr = {}
    for q, r, s in mod.PRIMES:
        t = np.zeros(q, dtype=bool)
        t[(A[0][0] + A[0][1] * r) % q] = True; t[(A[1][0] + A[1][1] * r) % q] = True
        qr[q] = t
    mod.QR = qr
    seen = []
    orig = mod.kpow
    def kpow_rec(X, e):
        if e == K and X == G: seen.append(X)
        return orig(X, e)
    mod.kpow = kpow_rec
    argv = sys.argv
    sys.argv = ['beal_44p.py', '110', '--workers', '1']
    import io, contextlib
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf): mod.main()
    finally:
        sys.argv = argv; mod.kpow = orig
    out = buf.getvalue()
    surv = [l for l in out.splitlines() if l.startswith('G in boxes')]
    return bool(seen), rec, (surv[0] if surv else '')

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    Ks = [int(k) for k in args[0].split(',')] if args else [5, 6, 7, 9, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67]
    domut = '--mut' in sys.argv
    os.makedirs(os.path.join(HERE, 'main_runs'), exist_ok=True); os.chdir(os.path.join(HERE, 'main_runs'))
    rng = random.Random(20261215)
    rows = []
    for K in Ks:
        g = math.gcd(12, K); lo, hi = -((K - 1) // 2), K // 2
        picks = [(g - 1, lo, K - 1, '+'), (g - 1, hi, K - 1, '-'), (0, -2, 0, '-'), (0, 2, 0, '+')]
        if lo == -2: picks = picks[:2] + [(0, 2, 0, '+'), (0, -2, 1, '+')]
        for j, m, a0, side in picks:
            t0 = time.time()
            delta, best = plant(K, j, m, a0, side, rng)
            if best is None:
                print(f"K={K} (j,m,a0)=({j},{m},{a0}) side {side}: no planted G inside (box too small)", flush=True); continue
            score, G, A, rp, rm = best
            found, rec, line = run(load(), K, (j, m, a0), G, A)
            assert rec['delta_main'] == delta, "main()'s delta differs from mine"
            msg = (f"K={K} (j,m,a0)=({j},{m},{a0}) edge {side}: G={G} |s+(A)|^2/2^57={rp:.6f} |s-(A)|^2/2^57={rm:.6f} "
                   f"tasks {rec['ntasks']} m-range {min(rec['m_by_K'][K])}..{max(rec['m_by_K'][K])} FOUND={found}")
            row = dict(K=K, jma=[j, m, a0], side=side, G=G, rp=rp, rm=rm, found=found, ntasks=rec['ntasks'])
            if domut:
                f1, rec1, _ = run(load('skipm', m), K, (j, m, a0), G, A)
                f2, rec2, _ = run(load('dwrong'), K, (j, m, a0), G, A)
                msg += f" | MUTANT skipm FOUND={f1} (tasks {rec1['ntasks']}) | MUTANT dwrong FOUND={f2}"
                row.update(mut_skipm=f1, mut_dwrong=f2)
            print(msg + f"  ({time.time()-t0:.1f}s)  [{line}]", flush=True)
            rows.append(row)
    nf = sum(r['found'] for r in rows)
    print(f"SUMMARY planted {len(rows)}, found {nf}" + (f", skipm found {sum(r['mut_skipm'] for r in rows)}, dwrong found {sum(r['mut_dwrong'] for r in rows)}" if domut else ''))
    json.dump(rows, open(os.path.join(HERE, 's6_m2_plant_%s.json' % ('_'.join(map(str, Ks)) if len(Ks) < 5 else 'all')), 'w'), default=str)

if __name__ == '__main__':
    main()
