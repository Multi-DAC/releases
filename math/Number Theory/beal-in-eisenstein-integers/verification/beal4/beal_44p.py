"""Beal over Z[w], case {4,4} with both fourth powers on the same side: x^4 + y^4 = W (2026-12-15, making drive).

Conditional on the Beal paper's Theorem 1.3: |x^4|, |y^4|, |W| < 2^(LOGN/2), LOGN = 110.
W = z^k, k >= 4, x, y, z pairwise coprime. If W is a fourth power the solution reads z'^4 - x^4 = y^4 and is in
beal_44m.py (opposite sides); so only the classes K in {6, 9} and primes 5..67 are searched here (K | k, K != 4).
Why every case has such a K (corrected 12-15 after the refuter: "every k >= 4" was false, e.g. k = 71): if z is not
a unit, N(z) >= 3 and 3^70 > 2^110 force k <= 69, and every 4 <= k <= 69 with 4 not dividing k has a divisor in
{6, 9} or a prime 5..67 (finite loop: work/beal4-refute/check_classes.py); if z is a unit, W is a unit, and every
unit of Z[w] is a fifth power, so K = 5 applies with a unit G.

Descent in O = Z[zeta12] = Z[w][i] (class number 1). Elements are pairs (alpha, beta) of Z[w] meaning alpha + i beta.
A = x^2 + i y^2 and tau(A) = x^2 - i y^2 (tau: i -> -i, w fixed) multiply to W. The ideal (A, tau A) contains
A + tau A = 2x^2 and A - tau A = 2i y^2, hence 2(x^2, y^2) = (2) (x, y coprime in Z[w]). 2 = -i(1+i)^2 and (1+i) is
prime in O (w is inert mod (1+i): X^2+X+1 is irreducible over F_2). So for every prime P != (1+i), P divides at
most one of A, tau A and v_P(A) = v_P(W) = k v_P(z): A = eps (1+i)^a Gamma^k with eps a unit. With K | k:
    A = delta * G^K,   delta = zeta^j eta^m (1+i)^a0,  0 <= j < gcd(12, K), m in K consecutive integers, 0 <= a0 < K,
zeta = zeta12 = -i w, eta = 1 + zeta12 (fundamental unit: checked below by a finite search).
Bound: the embeddings s+-(alpha + i beta) = alpha^ +- i beta^ (w -> e^(2 pi i/3)) and their conjugates give
|s+-(A)| <= |x|^2 + |y|^2 < 2 * 2^(LOGN/4) =: BA (2^28.5 at LOGN = 110). So |s+-(G)| < R+- = (BA / |s+-(delta)|)^(1/K).
Enumerate G = (alpha, beta) with |alpha^|, |beta^| <= (R+ + R-)/2 and both conjugate bounds; filter A's coordinates
alpha_A, beta_A by quadratic residues at primes q = 1 mod 12 (images w -> r, i -> +-s give alpha_A, beta_A mod q);
survivors exactly: alpha_A = x^2, beta_A = y^2 in Z[w], then W = x^4 + y^4 and its perfect-power exponents.

Usage: python -I beal_44p.py [LOGN] [--workers K] [--mutant] [--k1]
  --mutant: complement the quadratic-residue test at the first prime; the control 2^4 + 2^4 = 2^5
            (A = 4 + 4i = -(1+i)^5, reachable in every class) must vanish.
  --k1: machinery check, a single class K = 1 with delta = 1 (every A in the box; small LOGN only).
"""
import sys, math, time, json, cmath
import numpy as np
from multiprocessing import Pool

def emul(x, y):
    a, b = x; c, d = y
    return (a*c - b*d, a*d + b*c - b*d)

def eadd(x, y): return (x[0] + y[0], x[1] + y[1])
def esub(x, y): return (x[0] - y[0], x[1] - y[1])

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

SQ3 = math.sqrt(3.0)
WC = complex(-0.5, SQ3 / 2)

def ec(x):
    return x[0] + x[1] * WC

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

# ---- Z[zeta12] as pairs (alpha, beta) of Z[w] ----
def kmul(X, Y):
    (a, b), (c, d) = X, Y
    return (esub(emul(a, c), emul(b, d)), eadd(emul(a, d), emul(b, c)))

def kpow(X, e):
    if e < 0:
        X = kinv_unit(X); e = -e
    r = ((1, 0), (0, 0))
    while e:
        if e & 1: r = kmul(r, X)
        X = kmul(X, X); e >>= 1
    return r

ZETA = ((0, 0), (0, -1))           # -i w
ETA = ((1, 0), (0, -1))            # 1 + zeta12
ONEI = ((1, 0), (1, 0))            # 1 + i
ONE = ((1, 0), (0, 0))

def kinv_unit(U):
    # inverse of a unit: search among zeta^j eta^m is circular; use U^-1 = conj-product: for units of O,
    # U * tau(U) * sigma(U) * sigma tau(U) = N(U) = +-1, so U^-1 = +- tau(U) sigma(U) sigma tau(U).
    (a, b) = U
    conj = lambda x: (x[0] - x[1], -x[1])            # w -> w^2 on Z[w]
    tU = (a, (-b[0], -b[1]))
    sU = (conj(a), conj(b))
    stU = (conj(a), (-conj(b)[0], -conj(b)[1]))
    P = kmul(kmul(tU, sU), stU)
    N = kmul(U, P)
    assert N in (ONE, (((-1, 0)), (0, 0))), N
    return P if N == ONE else ((-P[0][0], -P[0][1]), (-P[1][0], -P[1][1]))

def emb(X):
    a, b = X
    return ec(a) + 1j * ec(b), ec(a) - 1j * ec(b)

def check_fundamental_unit():
    """Every unit is zeta^j eta^m: log|s+| is a homomorphism on units with kernel the roots of unity (Kronecker), so
    it suffices that no unit has 1 < |s+(u)| < |s+(eta)|. Such u has |s+-(u)| < |s+(eta)|: a finite box."""
    Rp = abs(emb(ETA)[0])
    rho = Rp + 1e-9
    E = [(a, b) for a in range(-4, 5) for b in range(-4, 5) if abs(ec((a, b))) <= rho]
    bad, units = [], 0
    for al in E:
        for be in E:
            p, m = emb((al, be))
            if abs(p) < rho and abs(m) < rho:
                # unit test: |s+ s-|^2 = N_{K/Q} = 1
                if abs(abs(p * m) - 1) < 1e-9:
                    units += 1
                    if 1 + 1e-9 < abs(p) < Rp - 1e-9:
                        bad.append((al, be))
    # roots of unity: zeta^j, j < 12, distinct, and zeta^12 = 1
    roots = [kpow(ZETA, j) for j in range(12)]
    assert len(set(roots)) == 12 and kpow(ZETA, 12) == ONE
    assert abs(abs(emb(ETA)[0] * emb(ETA)[1]) - 1) < 1e-12
    return Rp, units, bad

def split_primes12(count):
    out, q = [], 13
    while len(out) < count:
        if all(q % p for p in range(2, int(q**0.5) + 1)):
            r = next(t for t in range(2, q) if (t*t + t + 1) % q == 0)
            s = next(t for t in range(2, q) if (t*t + 1) % q == 0)
            out.append((q, r, s))
        q += 12
    return out

PRIMES = split_primes12(12)
QR = {q: np.array([pow(a, (q - 1) // 2, q) in (0, 1) for a in range(q)], dtype=bool) for q, r, s in PRIMES}

def kimg(X, q, r, s):
    """Images of X in F_q under (w -> r, i -> s) and (w -> r, i -> -s)."""
    a, b = X
    av = (a[0] + a[1] * r) % q; bv = (b[0] + b[1] * r) % q
    return (av + s * bv) % q, (av - s * bv) % q

def lattice_disk(rho):
    """Elements a + b w (incl. 0) with |.| <= rho, as int64 arrays."""
    A, B = [], []
    bmax = int(2 * rho / SQ3) + 2
    for b in range(-bmax, bmax + 1):
        im = b * SQ3 / 2
        if abs(im) > rho + 1e-9: continue
        half = math.sqrt(max(0.0, rho * rho - im * im))
        lo = math.floor(b / 2 - half) - 1; hi = math.ceil(b / 2 + half) + 1
        a = np.arange(lo, hi + 1, dtype=np.int64)
        re = a - b / 2
        keep = re * re + im * im <= rho * rho * (1 + 1e-12) + 1e-9
        A.append(a[keep]); B.append(np.full(int(keep.sum()), b, dtype=np.int64))
    return np.concatenate(A), np.concatenate(B)

def powmod_arr(x, e, q):
    r = np.ones_like(x); x = x.copy()
    while e:
        if e & 1: r = (r * x) % q
        x = (x * x) % q; e >>= 1
    return r

def work(task):
    K, delta, BA, jma, mutant = task
    # embeddings multiplicatively: emb() of a very unbalanced unit power cancels catastrophically in floats
    (j, m, a0) = jma
    ez, ee, ei = emb(ZETA), emb(ETA), emb(ONEI)
    sp = ez[0]**j * ee[0]**m * ei[0]**a0; sm = ez[1]**j * ee[1]**m * ei[1]**a0
    Rp = (BA / abs(sp)) ** (1.0 / K) * (1 + 1e-9)
    Rm = (BA / abs(sm)) ** (1.0 / K) * (1 + 1e-9)
    rho = (Rp + Rm) / 2
    la, lb = lattice_disk(rho)
    lc = la + lb * WC
    n = len(la)
    cand, total = [], 0
    step = max(1, 4_000_000 // max(1, n))
    for lo in range(0, n, step):
        hi = min(n, lo + step)
        ac = lc[lo:hi, None]; bc = lc[None, :]
        p = np.abs(ac + 1j * bc); m = np.abs(ac - 1j * bc)
        ii, jj = np.nonzero((p < Rp) & (m < Rm))
        ii = ii + lo
        if len(ii) == 0: continue
        total += len(ii)
        a1, b1, a2, b2 = la[ii], lb[ii], la[jj], lb[jj]
        idx = np.arange(len(ii))
        for q, r, s in PRIMES:
            av = (a1[idx] + b1[idx] * r) % q; bv = (a2[idx] + b2[idx] * r) % q
            hp = powmod_arr((av + s * bv) % q, K, q); hm = powmod_arr((av - s * bv) % q, K, q)
            dp, dm = kimg(delta, q, r, s)
            Hp = (hp * dp) % q; Hm = (hm * dm) % q
            inv2 = pow(2, q - 2, q); inv2s = pow(2 * s, q - 2, q)
            alA = ((Hp + Hm) * inv2) % q; beA = ((Hp - Hm) * inv2s) % q
            keep = QR[q][alA] & QR[q][beA]
            if mutant and q == PRIMES[0][0]: keep = ~keep
            idx = idx[keep]
            if len(idx) == 0: break
        for t in idx:
            G = ((int(a1[t]), int(b1[t])), (int(a2[t]), int(b2[t])))
            cand.append(G)
    hits = []
    for G in cand:
        if G == ((0, 0), (0, 0)): continue
        A = kmul(delta, kpow(G, K))
        alA, beA = A
        if alA == (0, 0) or beA == (0, 0): continue
        x = exact_root(alA, 2); y = exact_root(beA, 2)
        if x is None or y is None: continue
        x4, y4 = epow(x, 4), epow(y, 4)
        W = eadd(x4, y4)
        tA = (alA, (-beA[0], -beA[1]))
        assert kmul(A, tA) == (W, (0, 0))
        hits.append((K, x, y, W))
    return total, len(cand), hits

def perfect_exponents(W, top=70):
    out = []
    for m in range(2, top):
        if exact_root(W, m) is not None:
            out.append(m)
    return out

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    LOGN = int(args[0]) if args else 110
    workers = int(sys.argv[sys.argv.index('--workers') + 1]) if '--workers' in sys.argv else 20
    mutant = '--mutant' in sys.argv
    k1 = '--k1' in sys.argv
    BA = 2.0 * 2.0 ** (LOGN / 4.0)          # |x|^4 < 2^(LOGN/2)  =>  |x|^2 < 2^(LOGN/4); |s(A)| <= |x|^2 + |y|^2
    t0 = time.time()
    Rp, units, bad = check_fundamental_unit()
    print(f"fundamental unit check: |s+(eta)| = {Rp:.6f}; units in box {units}; units with 1 < |s+| < |s+(eta)|: {len(bad)}")
    assert not bad
    classes = [1] if k1 else [5, 6, 7, 9] + [p for p in range(11, 68) if all(p % d for d in range(2, p))]
    tasks = []
    for K in classes:
        g = math.gcd(12, K)
        for j in range(g if K > 1 else 1):
            for m in (range(-((K - 1) // 2), K // 2 + 1) if K > 1 else [0]):
                for a0 in range(K if K > 1 else 1):

                    delta = kmul(kmul(kpow(ZETA, j), kpow(ETA, m)), kpow(ONEI, a0))
                    tasks.append((K, delta, BA, (j, m, a0), mutant))
    print(f"{{4,4}}+ LOGN={LOGN} k1={k1} mutant={mutant}: classes {classes}, deltas {len(tasks)}, BA = 2^{math.log2(BA):.3f}", flush=True)
    total, ncand, hits = 0, 0, []
    with Pool(workers) as pool:
        for t, c, h in pool.imap_unordered(work, tasks, chunksize=1):
            total += t; ncand += c; hits.extend(h)
    seen, uniq = set(), []
    for K, x, y, W in hits:
        key = (min(x, y), max(x, y))
        if key not in seen:
            seen.add(key); uniq.append((K, x, y, W))
    prim = [h for h in uniq if enorm(egcd(h[1], h[2])) == 1]
    unit_only = [h for h in prim if enorm(h[1]) == 1 and enorm(h[2]) == 1]
    nonunit = [h for h in prim if h not in unit_only]
    print(f"G in boxes {total:.4e}, residue survivors {ncand}, exact hits {len(hits)}, distinct pairs {len(uniq)}: "
          f"primitive {len(prim)} (all-unit {len(unit_only)}, non-unit {len(nonunit)}); {time.time()-t0:.1f}s")
    rep = []
    for K, x, y, W in (nonunit if not k1 else nonunit[:3]):
        pe = perfect_exponents(W)
        print(f"  PRIMITIVE NON-UNIT K={K}: {x}^4 + {y}^4 = {W}; perfect exponents {pe}")
        rep.append({"K": K, "x": list(x), "y": list(y), "W": list(W), "perfect": pe})
    for h in unit_only[:6]:
        print("  unit:", h)
    ctrl = any(h[1] == (2, 0) and h[2] == (2, 0) for h in uniq) or any({h[1], h[2]} <= {(2, 0), (-2, 0)} for h in uniq)
    print(f"positive control 2^4 + 2^4 = 2^5 found: {ctrl}")
    with open(f"result_44p_N{LOGN}{'_mut' if mutant else ''}{'_k1' if k1 else ''}.json", "w") as f:
        json.dump({"LOGN": LOGN, "k1": k1, "mutant": mutant, "boxes": total, "survivors": ncand,
                   "primitive_unit": len(unit_only), "primitive_nonunit": rep, "control": ctrl,
                   "pairs": sorted([[list(min(h[1], h[2])), list(max(h[1], h[2]))] for h in uniq]),
                   "prim_pairs": sorted([[list(min(h[1], h[2])), list(max(h[1], h[2]))] for h in prim])}, f)
    print("DONE", time.strftime("%H:%M:%S"))

if __name__ == "__main__":
    main()
