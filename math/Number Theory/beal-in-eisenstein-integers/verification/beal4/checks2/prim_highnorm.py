"""checks2 / item 1 and 6: the shared primitives of beal4's scripts at full scale (N close to 2^110), against
independent big-integer code written here (not copied from the scripts).

Imports beal4's modules unchanged and calls their functions. Independent code:
  - multiplication by the 2x2 matrix of a + b w acting on Z^2 (w^2 = -1 - w), powering by repeated multiplication;
  - integer e-th root by bisection on Python ints;
  - N(gcd(a, b)) = index of the ideal (a, b) in Z^2 = gcd of the 2x2 minors of the columns a, a*w, b, b*w;
  - residues (a + b r) mod q in Python ints, power by pow(); tables { x^e mod q : x in F_q }, 0 included.

Usage: python -I prim_highnorm.py [--mutant NAME] [--logn L] [--seed S] [--n N]
  mutants (each must make the high-norm check FAIL; run at --logn 56 they should mostly pass, showing the old range
  could not see them):
    root_f32   exact_root's norm-root guess computed from float32(n)
    gcd_wrap64 egcd's numerator wrapped to signed 64 bits (int64 overflow)
    res_int32  residues computed from coordinates cast to int32
    res_r2     the second prime's root r replaced by r + 1 (a non-first prime's residue corrupted)
"""
import sys, os, math, random, inspect, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
B4 = os.path.dirname(HERE)
sys.path.insert(0, B4)
import gpu_pairs, beal_eis, beal_one_small, beal_55, beal_44m, beal_44p

args = sys.argv[1:]
def opt(name, default):
    return type(default)(args[args.index(name) + 1]) if name in args else default
MUT = opt('--mutant', '')
LOGN = opt('--logn', 110)
SEED = opt('--seed', 20261215)
NS = opt('--n', 60)
rng = random.Random(SEED)
BOUND = 1 << LOGN

# ---------------- independent arithmetic ----------------
def imul(x, y):
    # matrix of multiplication by x = a + b w on basis (1, w): 1 -> a + b w, w -> a w + b w^2 = -b + (a - b) w
    a, b = x
    M = ((a, -b), (b, a - b))
    return (M[0][0] * y[0] + M[0][1] * y[1], M[1][0] * y[0] + M[1][1] * y[1])

def ipow(x, e):
    r = (1, 0)
    for _ in range(e):
        r = imul(r, x)
    return r

def inorm(x):
    # N(a + b w) = det of the multiplication matrix
    a, b = x
    return a * (a - b) + b * b

def iroot(n, e):
    """floor(n^(1/e)) by bisection on ints."""
    lo, hi = 0, 1
    while hi ** e <= n: hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** e <= n: lo = mid
        else: hi = mid
    return lo

def times_w(x):
    return imul((0, 1), x)

def ngcd(a, b):
    cols = [a, times_w(a), b, times_w(b)]
    g = 0
    for i in range(4):
        for j in range(i + 1, 4):
            g = math.gcd(g, cols[i][0] * cols[j][1] - cols[i][1] * cols[j][0])
    return g

def divides(g, a):
    # a / g in Z[w]  iff  a * conj(g) is 0 mod N(g) coordinatewise; conj(c + d w) = (c - d) - d w
    c, d = g
    t = imul(a, (c - d, -d)); n = inorm(g)
    return t[0] % n == 0 and t[1] % n == 0

def is_prime(q):
    return q > 1 and all(q % p for p in range(2, iroot(q, 2) + 1))

def random_elem(X):
    """Uniform-angle element with norm close to X from below (X >= 3)."""
    while True:
        rad = math.sqrt(X) * (1 - 2.0**-30 * (1 + rng.random()))
        th = rng.uniform(-math.pi, math.pi)
        re, im = rad * math.cos(th), rad * math.sin(th)
        b = int(round(2 * im / math.sqrt(3)))
        a = int(round(re + b / 2))
        for da in range(-3, 4):
            for db in range(-3, 4):
                x = (a + da, b + db)
                n = inorm(x)
                if 0 < n <= X and n > X - (X >> 20) - 64:
                    return x
        if X < 1000:
            # small X: enumerate
            L = [(p, q) for q in range(-40, 41) for p in range(-40, 41) if 0 < inorm((p, q)) <= X]
            return rng.choice(L)

def elems_of_norm(n):
    out = []
    bmax = iroot(4 * n // 3, 2) + 1
    for b in range(-bmax, bmax + 1):
        d = 4 * n - 3 * b * b
        if d < 0: continue
        s = math.isqrt(d)
        if s * s != d: continue
        for t in {s, -s}:
            if (b + t) % 2 == 0:
                out.append(((b + t) // 2, b))
    return out

UNITS = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]
MODS = {'gpu_pairs': gpu_pairs, 'beal_eis': beal_eis, 'beal_one_small': beal_one_small, 'beal_55': beal_55,
        'beal_44m': beal_44m, 'beal_44p': beal_44p}
ROOTMODS = ['gpu_pairs', 'beal_one_small', 'beal_55', 'beal_44m', 'beal_44p']   # beal_eis has no root test
# exponents each script actually passes to exact_root on values with N < 2^110 (grep "exact_root(" in beal4):
#   gpu_pairs l.213 e in exps = {4} / {4,5,6}; beal_one_small l.153 EXPS = (4,5,6); beal_44m l.136 K in CLASSES;
#   beal_55 l.178 K in CLASSES and l.193 perfect_exponents m = 2..69; beal_44p l.232 e = 2 (N < 2^55) and
#   l.244 perfect_exponents m = 2..69 (N(W) < 2^110)
USED = {'gpu_pairs': {4, 5, 6}, 'beal_one_small': {4, 5, 6}, 'beal_44m': set(beal_44m.CLASSES),
        'beal_55': set(range(2, 70)), 'beal_44p': set(range(2, 70))}

def mutate(mod, fname, old, new):
    src = inspect.getsource(getattr(mod, fname))
    if old not in src:
        print(f"  (mutant text not in {mod.__name__}.{fname}; that module left unmutated)"); return
    exec(compile(src.replace(old, new), f"<mutant {fname}>", "exec"), mod.__dict__)

if MUT == 'root_f32':
    for nm in ['gpu_pairs', 'beal_44p']:
        mutate(MODS[nm], 'exact_root', 'n ** (1.0 / e)', 'float(np.float32(n)) ** (1.0 / e)')
    beal_44m.np = np
    mutate(beal_44m, 'int_root_exact', 'n ** (1.0 / m)', 'float(np.float32(n)) ** (1.0 / m)')
if MUT == 'gcd_wrap64':
    for nm, mod in MODS.items():
        mutate(mod, 'egcd', 'num = emul(x, (c - d, -d))',
               'num = tuple(((t + (1 << 63)) % (1 << 64)) - (1 << 63) for t in emul(x, (c - d, -d)))')
if MUT == 'res_int32':
    mutate(gpu_pairs, 'residues', 't = (re % q', 're = re.astype(np.int32).astype(np.int64); im = im.astype(np.int32).astype(np.int64); t = (re % q')

fails = []
import collections
FAILKEY = collections.Counter()
def check(cond, msg):
    if not cond:
        fails.append(msg)
        FAILKEY[msg.split(' x=')[0].split(' w=')[0].split(': N(g)')[0].split(' on N(a)')[0]] += 1
        if len(fails) <= 15: print("  FAIL:", msg)
    return cond

t0 = time.time()
print(f"prim_highnorm LOGN={LOGN} seed={SEED} n={NS} mutant={MUT or 'none'}")

# ---------------- 0. prime lists and tables ----------------
plists = {
    'gpu_pairs 45': [(q, r) for q, r in gpu_pairs.split_primes(12, 16)],
    'gpu_pairs r2': [(q, r) for q, r in gpu_pairs.split_primes(60, 12)],
    'beal_one_small': list(beal_one_small.PRIMES),
    'beal_44p': [(q, r) for q, r, s in beal_44p.PRIMES],
}
for K, prs in beal_55.PR.items():
    plists[f'beal_55 K={K}'] = list(prs)
if MUT == 'res_r2':
    for k in plists:
        if len(plists[k]) > 1:
            q, r = plists[k][1]; plists[k][1] = (q, r + 1)
nprimes = 0
for name, prs in plists.items():
    for q, r in prs:
        nprimes += 1
        check(is_prime(q) and q % 3 == 1 and (r * r + r + 1) % q == 0, f"{name}: bad split prime/root ({q},{r})")
for q, r, s in beal_44p.PRIMES:
    check((s * s + 1) % q == 0 and q % 12 == 1, f"beal_44p: bad i-root ({q},{s})")
print(f"[0] prime lists: {len(plists)} lists, {nprimes} (q, r) pairs: q prime, q = 1 mod 3, r^2 + r + 1 = 0 mod q")

ntab = 0
tabs1 = beal_one_small.residue_tables()
for (q, e), t in tabs1.items():
    ntab += 1
    check(set(np.nonzero(t)[0].tolist()) == {pow(x, e, q) for x in range(q)}, f"beal_one_small table q={q} e={e}")
tabs55, p5 = beal_55.tables(False)
for (K, q), t in tabs55.items():
    ntab += 1
    check(set(np.nonzero(t)[0].tolist()) == {pow(x, K, q) for x in range(q)}, f"beal_55 table K={K} q={q}")
    check(all(int(p5[q][x]) == pow(x, 5, q) for x in range(q)), f"beal_55 p5 q={q}")
for q, r, s in beal_44p.PRIMES:
    ntab += 1
    check(set(np.nonzero(beal_44p.QR[q])[0].tolist()) == {x * x % q for x in range(q)}, f"beal_44p QR q={q}")
print(f"[0] residue tables: {ntab} tables equal {{x^e mod q}} (0 included)")

# ---------------- 1. residues at N close to 2^LOGN ----------------
X = BOUND - 1
els = [random_elem(X) for _ in range(NS * 20)]
els += [(rng.choice([-1, 1]) * iroot(X, 2), 0), (0, rng.choice([-1, 1]) * iroot(X, 2))]
maxc = max(max(abs(a), abs(b)) for a, b in els)
re = np.array([a for a, b in els], dtype=np.int64); im = np.array([b for a, b in els], dtype=np.int64)
nres = 0
for name in ['gpu_pairs 45', 'gpu_pairs r2']:
    prs = plists[name]
    for power in (1, 5):
        out = gpu_pairs.residues(re, im, prs, power=power)
        for (q, r), arr in zip(prs, out):
            ref = [pow((a + b * r) % q, power, q) for a, b in els]
            nres += len(els)
            check(arr.tolist() == ref, f"gpu_pairs.residues {name} q={q} power={power}")
prs = plists['beal_one_small']
saved = beal_one_small.PRIMES
beal_one_small.PRIMES = prs
beal_one_small.init(re, im, tabs1, False)
for (q, r), T in zip(prs, beal_one_small.G['T']):
    ref = [(a + b * r) % q for a, b in els]
    nres += len(els)
    check(T.tolist() == ref, f"beal_one_small residues q={q}")
beal_one_small.PRIMES = saved
# beal_44p.kimg on Python ints (used for delta)
for q, r, s in beal_44p.PRIMES:
    for a, b in els[:NS]:
        X2 = ((a, b), (b, a))
        p, m = beal_44p.kimg(X2, q, r, s)
        av = (a + b * r) % q; bv = (b + a * r) % q
        nres += 1
        check((p, m) == ((av + s * bv) % q, (av - s * bv) % q), f"beal_44p.kimg q={q}")
print(f"[1] residues: {nres} residue values at N in (X - X/2^20, X], X = 2^{LOGN}-1, max |coord| = 2^{math.log2(maxc):.2f}, "
      f"agree with Python-int (a + b r)^p mod q")

# ---------------- 2. e-th roots: true powers recovered, near misses rejected ----------------
EXPS = list(range(2, 70))
nrec = nrej = nund = nedge = 0
for e in EXPS:
    Xe = iroot(BOUND - 1, e)        # largest X with X^e < 2^LOGN
    if Xe < 1: continue
    xs = []
    if Xe >= 3:
        xs += [random_elem(Xe) for _ in range(NS // 2)] + [random_elem(rng.randint(max(3, Xe // 2), Xe)) for _ in range(NS)]
        # edge: every element of the largest attained norm <= Xe
        edge = []
        if Xe < (1 << 40):          # e >= 3 (for e = 2 the norm scan is 2^27 rows; e = 2 gets random cases only)
            n = Xe
            while not elems_of_norm(n): n -= 1
            edge = elems_of_norm(n); nedge += len(edge)
        xs += edge
        # rational and branch-cut cases
        m = iroot(Xe, 2)
        xs += [(m, 0), (-m, 0), (0, m), (m, m), (-m, -m)]
    xs += UNITS
    for x in xs:
        v = ipow(x, e)
        assert inorm(v) < BOUND
        for nm in ROOTMODS:
            mod = MODS[nm]
            if e not in USED[nm]: continue
            y = mod.exact_root(v, e)
            nrec += 1
            check(y is not None and ipow(y, e) == v, f"{nm}.exact_root missed true power: e={e} x={x} N(x)={inorm(x)}")
        # near misses
        for d in [(1, 0), (0, 1), (-1, 0), (1, 1)]:
            w = (v[0] + d[0], v[1] + d[1])
            nw = inorm(w)
            if nw == 0: continue
            t = iroot(nw, e)
            if t ** e == nw:
                nund += 1; continue       # norm happens to be a perfect power: not decided independently, skip
            for nm in ROOTMODS:
                if e not in USED[nm]: continue
                y = MODS[nm].exact_root(w, e)
                nrej += 1
                check(y is None, f"{nm}.exact_root accepted a non-power e={e} w={w}")
print(f"[2] exact_root: {nrec} true e-th powers (e = 2..69, N(x) in [X_e/2, X_e], X_e = max N(x) with N(x)^e < 2^{LOGN}, incl. {nedge} edge elements of the "
      f"largest attained norm, rational/branch-cut and unit cases) checked for recovery; {nrej} near misses checked for "
      f"rejection ({nund} near misses had a perfect-power norm and were skipped)")

# ---------------- 2b. integer-root helpers and max-norm bounds ----------------
nb = 0
for e in range(4, 70):
    Xe = iroot(BOUND - 1, e)
    nb += 1
    check(gpu_pairs.max_norm(e, LOGN) == Xe, f"gpu_pairs.max_norm e={e}")
    for t in [Xe, max(Xe - 1, 1), Xe + 1]:
        n = t ** e
        if n >= BOUND * (1 << 8): continue
        check(beal_44m.int_root_exact(n, e) == t, f"beal_44m.int_root_exact({t}^{e})")
        check(beal_44m.int_root_exact(n + 1, e) is None, f"beal_44m.int_root_exact({t}^{e}+1)")
print(f"[2b] gpu_pairs.max_norm(e, {LOGN}) = floor((2^{LOGN}-1)^(1/e)) for e = 4..69; beal_44m.int_root_exact exact at the edge")

# ---------------- 3. egcd and the primitivity filter ----------------
ng = 0
for trial in range(NS * 10):
    kind = trial % 3
    if kind == 0:
        a, b = random_elem(BOUND - 1), random_elem(BOUND - 1)
    else:
        lc = rng.randint(2, min(60, LOGN - 4)) if kind == 1 else 1
        c = random_elem(max(3, 1 << lc)) if kind == 1 else rng.choice(UNITS)
        Xr = (BOUND - 1) // inorm(c)
        x, y = random_elem(Xr), random_elem(Xr)
        a, b = imul(c, x), imul(c, y)
        assert inorm(a) < BOUND and inorm(b) < BOUND
    ref = ngcd(a, b)
    for nm, mod in MODS.items():
        ng += 1
        try:
            g = mod.egcd(a, b)
        except Exception as ex:
            check(False, f"{nm}.egcd raised {ex!r} on N(a)=2^{math.log2(inorm(a)):.1f}")
            continue
        check(inorm(g) == ref and divides(g, a) and divides(g, b),
              f"{nm}.egcd: N(g)={inorm(g)} vs index {ref}")
        check((inorm(g) == 1) == (ref == 1), f"{nm}: primitivity verdict differs")
print(f"[3] egcd: {ng} calls (6 modules x {NS*10} pairs: random pairs, pairs with a planted common factor of norm up to "
      f"2^60, unit multiples) at N close to 2^{LOGN}: N(egcd) = gcd of minors, g divides both, primitivity verdict agrees")

for k, v in sorted(FAILKEY.items()): print(f"  failures [{v}] {k}")
print(f"FAILURES: {len(fails)}   ({time.time()-t0:.0f}s)")
print("RESULT:", "PASS" if not fails else "FAIL")
