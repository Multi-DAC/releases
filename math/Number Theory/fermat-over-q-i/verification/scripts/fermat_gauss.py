"""fermat_gauss.py -- exhaustive search for x^p + y^p = z^p over Z[i] (and, as a control, Z[w]) inside N^p <= 2^L.

Written 2026-12-15 (swarm gauss-build, lane gausssearch). Standard library only, exact integer arithmetic only.
Run with python -I.

Elements are pairs (a, b) meaning a + b*g, where g = i (g^2 = -1) for --ring gauss and g = w (g^2 = -1 - w) for
--ring eis. Norms: gauss a^2 + b^2, eis a^2 - ab + b^2. The bound is N(v)^p <= 2^L for each of x, y, z, i.e.
N(v) <= N_max := floor(2^(L/p)) (computed with integers; N_max^p <= 2^L < (N_max+1)^p is asserted).

Subcommands
  B     Method B, lemma-free brute force over all pairs (x, y) with zero INCLUDED, by exact table lookup of z^p.
        Reports E (nonzero elements in the region), trivial hits (xyz = 0; must equal 3E + 1) and nontrivial hits
        (xyz != 0). --plant adds one fake table entry x0^p + y0^p for a random pair and requires that the search
        reports exactly the two planted pairs (x0, y0), (y0, x0).
  A     Method A, the S-set lemma (see fermat_eis.py): x + y, z - x, z - y in
        S = { unit * prod_{pi | p} pi^a * c^p : N(s)^p <= 2^(2p + L) }; search S^3.
        Controls in the same run: (i) S is recomputed by an independent factor-out routine over every element of
        norm <= the S bound and must agree as a set; (ii) zero control: with S0 = S u {0} and zeros allowed the search
        must find exactly 3 * #{s in S : N(s) <= N_max} + 1 triples, all with xyz = 0 (if there are no others);
        (iii) mutant (units removed from S), as in fermat_eis.py.
  C     p = 13 style sieve (gauss only), symmetric form X^p + Y^p + Z^p = 0 (Z = -z, p odd), sorted
        N(X) >= N(Y) >= N(Z), X scaled by a unit into the sector a > 0, b >= 0, triangle bound 4 N(Y)^p >= N(X)^p,
        and split primes q = 1 mod 4p: six maps phi: Z[i] -> F_q; a solution needs -(phi(X)^p + phi(Y)^p) to be a
        p-th power in F_q. Every survivor is checked exactly against the full table of Z^p, Z = 0 INCLUDED (so the
        trivial solutions (X, -X, 0), X in the sector, must all be found: exactly |F| of them).
        hom-check (always on): phi(w^p) == phi(w)^p mod q for every table element w and all six maps; this is the
        property the filter's soundness rests on, and the only control here that a wrong root r can fail.
        --parity adds the (1+i) filter (skip pairs with X and Y both divisible by 1+i; only valid for PRIMITIVE
        solutions, so it is off by default). --nplant k plants k fake Z^p entries for pairs that pass every residue
        filter and requires all k to be reported.
  --mutant drop|nopi|badroot   deliberately broken runs (B: one z-table entry removed; A: S built without the
        primes above p; C: a non-root r for the third q). Each must make its control FAIL (exit 1).
  W     Windowed brute force, no residue filter (gauss): the same symmetric form, sector and triangle window as C,
        every pair in the window tested by exact table lookup (C-level set intersection on an injective linear integer
        encoding of Z[g]). Third method at p = 13.
"""
import argparse
import bisect
import math
import random
import sys
import time


class Ring:
    def __init__(self, name):
        self.name = name
        if name == "gauss":
            self.c0, self.c1 = -1, 0  # i^2 = -1
            self.units = [(1, 0), (-1, 0), (0, 1), (0, -1)]
        elif name == "eis":
            self.c0, self.c1 = -1, -1  # w^2 = -1 - w
            self.units = [(1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)]  # +-1, +-w, +-w^2
        else:
            raise ValueError(name)
        # units must be exactly the elements of norm 1
        assert sorted(self.units) == sorted(self.elements(1)), "unit list mismatch"

    def mul(self, x, y):
        a, b = x
        c, d = y
        bd = b * d
        return (a * c + self.c0 * bd, a * d + b * c + self.c1 * bd)

    @staticmethod
    def add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    @staticmethod
    def sub(x, y):
        return (x[0] - y[0], x[1] - y[1])

    def norm(self, x):
        a, b = x
        return a * a + self.c1 * a * b - self.c0 * b * b

    def conj(self, x):
        a, b = x
        return (a + self.c1 * b, -b)

    def power(self, x, n):
        r = (1, 0)
        base = x
        while n:
            if n & 1:
                r = self.mul(r, base)
            base = self.mul(base, base)
            n >>= 1
        return r

    def elements(self, nmax):
        """All nonzero a + b g with N <= nmax (inclusive)."""
        B = math.isqrt(4 * nmax // 3 + 4) + 1
        out = []
        for a in range(-B, B + 1):
            for b in range(-B, B + 1):
                n = a * a + self.c1 * a * b - self.c0 * b * b
                if 0 < n <= nmax:
                    out.append((a, b))
        return out

    def divide(self, x, d):
        """x / d if d | x, else None."""
        n = self.norm(d)
        num = self.mul(x, self.conj(d))
        if num[0] % n or num[1] % n:
            return None
        return (num[0] // n, num[1] // n)

    def gcd(self, x, y):
        while y != (0, 0):
            n = self.norm(y)
            num = self.mul(x, self.conj(y))
            best = None
            for da in (0, 1):
                for db in (0, 1):
                    q = (num[0] // n + da, num[1] // n + db)
                    r = self.sub(x, self.mul(q, y))
                    if best is None or self.norm(r) < self.norm(best):
                        best = r
            assert self.norm(best) < n, "Euclid step failed"
            x, y = y, best
        return x

    def primitive(self, s):
        x, y, z = s
        return all(self.norm(self.gcd(u, v)) == 1 for u, v in ((x, y), (x, z), (y, z)))

    def primes_above(self, p):
        cands = [e for e in self.elements(p) if self.norm(e) == p]
        if not cands:
            return [(p, 0)]  # inert
        pi = cands[0]
        pc = self.conj(pi)
        assert all(self.mul(u, pi) != pc for u in self.units), "p ramified?"
        return [pi, pc]


def iroot_floor(v, k):
    """Largest n >= 0 with n^k <= v (exact)."""
    n = int(round(v ** (1.0 / k))) if v.bit_length() < 1000 else 1 << (v.bit_length() // k)
    while n > 0 and n ** k > v:
        n -= 1
    while (n + 1) ** k <= v:
        n += 1
    assert n ** k <= v < (n + 1) ** k
    return n


def nmax_exact(L, p):
    n = iroot_floor(1 << L, p)
    assert n ** p <= (1 << L) < (n + 1) ** p
    return n


def primes_list(lo, hi):
    return [p for p in range(max(lo, 2), hi + 1) if all(p % d for d in range(2, math.isqrt(p) + 1))]


def say(*a):
    print(*a, flush=True)


# ----------------------------------------------------------------------------------------------- Method B (brute)

def method_B(R, p, L, plant_seed=None, xpart=(0, 1), mutant=None):
    t0 = time.time()
    Nmax = nmax_exact(L, p)
    els = [(0, 0)] + R.elements(Nmax)
    E = len(els) - 1
    M = 1 << (L // 2 + 8)  # |coordinates| of v^p and of sums of two are < 2^(L/2 + 2) < M/2: encoding is injective
    pw = []
    inv = {}
    for e in els:
        v = R.power(e, p)
        assert abs(v[0]) < M // 4 and abs(v[1]) < M // 4
        k = v[0] * M + v[1]
        assert k not in inv, "two elements with the same p-th power"
        inv[k] = e
        pw.append(k)
    planted = None
    if plant_seed is not None:
        rng = random.Random(plant_seed)
        while True:
            i, j = rng.randrange(1, len(els)), rng.randrange(1, len(els))
            x0, y0 = els[i], els[j]
            if x0 == y0 or x0 == (-y0[0], -y0[1]):
                continue
            key = pw[i] + pw[j]
            if key in inv:
                continue
            break
        inv[key] = "PLANT"
        planted = (x0, y0)
    Pset = frozenset(inv)
    if mutant == "drop":
        Pset = Pset - {pw[len(els) // 2]}  # MUTANT: one nonzero element's p-th power missing from the z table
    trivial = 0
    nontriv = []
    plant_hits = []
    xi, xn = xpart  # run x over els[xi::xn] only (els[0] is 0); expected trivial count adjusted below
    xs = list(range(xi, len(els), xn))
    for k in xs:
        x, px = els[k], pw[k]
        for s in Pset.intersection(map(px.__add__, pw)):
            z = inv[s]
            y = inv[s - px]
            if z == "PLANT":
                plant_hits.append((x, y))
                continue
            # exact re-check in tuple arithmetic
            assert R.add(R.power(x, p), R.power(y, p)) == R.power(z, p)
            if x == (0, 0) or y == (0, 0) or z == (0, 0):
                trivial += 1
            else:
                nontriv.append((x, y, z))
    prim = [s for s in nontriv if R.primitive(s)]
    dt = time.time() - t0
    # trivial hits per x: x = 0 gives (0, y, y) for all E + 1 values of y; x != 0 gives (x, 0, x) and (x, -x, 0)
    exp_triv = sum((E + 1) if k == 0 else 2 for k in xs)
    ok_triv = trivial == exp_triv
    line = ("B ring=%s p=%d L=%d N_max=%d E=%d xpart=%d/%d (x count %d) trivial=%d (expected %d%s %s) nontrivial=%d "
            "primitive=%d time=%.1fs" %
            (R.name, p, L, Nmax, E, xi, xn, len(xs), trivial, exp_triv, " = 3E+1" if xn == 1 else "",
             "OK" if ok_triv else "MISMATCH", len(nontriv), len(prim), dt))
    if planted is not None:
        exp = sorted([planted, (planted[1], planted[0])])
        ok_pl = sorted(plant_hits) == exp
        line += " | plant %s+%s: reported %d %s" % (planted[0], planted[1], len(plant_hits),
                                                     "OK" if ok_pl else "FAIL %s" % plant_hits)
    say(line)
    if R.name == "gauss":
        for s in nontriv:
            say("   NONTRIVIAL:", s, "primitive" if R.primitive(s) else "")
    return dict(p=p, Nmax=Nmax, E=E, trivial=trivial, nontriv=len(nontriv), prim=len(prim), time=dt, ok=ok_triv)


# ----------------------------------------------------------------------------------------------- Method A (S-set)

def build_S(R, p, L, mutant=None):
    lim = 1 << (2 * p + L)  # |s| <= 2R  <=>  N(s)^p <= 2^(2p + L)
    pis = R.primes_above(p)
    prods = [((1, 0), 1)]
    for pi in ([] if mutant == "nopi" else pis):  # MUTANT nopi: drop the factors above p
        npi = R.norm(pi)
        new = []
        for P, NP in prods:
            Q, NQ = P, NP
            while NQ ** p <= lim:
                new.append((Q, NQ))
                Q, NQ = R.mul(Q, pi), NQ * npi
        prods = new
    cmax = iroot_floor(lim, p * p)  # N(c)^(p^2) <= lim is necessary
    cs = R.elements(cmax)
    S = set()
    for P, NP in prods:
        for c in cs:
            if (NP * R.norm(c) ** p) ** p > lim:
                continue
            base = R.mul(P, R.power(c, p))
            for u in R.units:
                S.add(R.mul(u, base))
    return sorted(S), pis


def S_independent(R, p, L, pis):
    """Every nonzero s with N(s)^p <= 2^(2p+L) that is unit * prod pi^a * c^p, by factoring out the pi's."""
    lim = 1 << (2 * p + L)
    smax = iroot_floor(lim, p)
    cmax = iroot_floor(smax, p)
    cp = set(R.power(c, p) for c in R.elements(cmax))
    out = set()
    for s in R.elements(smax):
        r = s
        for pi in pis:
            while True:
                q = R.divide(r, pi)
                if q is None:
                    break
                r = q
        if any(R.mul(u, r) in cp for u in R.units):
            out.add(s)
    return out


def search_S(R, p, Nmax, S, allow_zero=False):
    sols = set()
    Sl = list(S)
    pc = {}

    def pw(v):
        r = pc.get(v)
        if r is None:
            r = pc[v] = R.power(v, p)
        return r

    norm = R.norm
    for s1 in Sl:
        for s2 in Sl:
            t0, t1 = s1[0] + s2[0], s1[1] + s2[1]
            for s3 in Sl:
                a, b = t0 + s3[0], t1 + s3[1]
                if a & 1 or b & 1:
                    continue
                z = (a >> 1, b >> 1)
                x = (z[0] - s2[0], z[1] - s2[1])
                y = (z[0] - s3[0], z[1] - s3[1])
                if not allow_zero and (x == (0, 0) or y == (0, 0) or z == (0, 0)):
                    continue
                if norm(x) > Nmax or norm(y) > Nmax or norm(z) > Nmax:
                    continue
                if R.add(pw(x), pw(y)) == pw(z):
                    sols.add((x, y, z))
    return sols


def method_A(R, p, L, check_S=True, mutant=None):
    t0 = time.time()
    Nmax = nmax_exact(L, p)
    S, pis = build_S(R, p, L, mutant=mutant)
    line = "A ring=%s p=%d L=%d N_max=%d pis=%s |S|=%d" % (R.name, p, L, Nmax, pis, len(S))
    ok = True
    if check_S:
        Si = S_independent(R, p, L, pis)
        same = Si == set(S)
        ok &= same
        line += " S_indep=%s" % ("same" if same else "DIFFERENT(%d vs %d)" % (len(Si), len(S)))
    sols = search_S(R, p, Nmax, S)
    prim = {s for s in sols if R.primitive(s)}
    line += " hits=%d primitive=%d primitive_all_units=%s" % (
        len(sols), len(prim), all(R.norm(v) == 1 for s in prim for v in s))
    Sm = [s for s in S if R.norm(s) != 1]
    line += " | mutant(no units in S): primitive=%d" % len({s for s in search_S(R, p, Nmax, Sm) if R.primitive(s)})
    # zero control
    S0 = list(S) + [(0, 0)]
    z0 = search_S(R, p, Nmax, S0, allow_zero=True)
    triv = [s for s in z0 if (0, 0) in s]
    nz = [s for s in z0 if (0, 0) not in s]
    exp = 3 * sum(1 for s in S if R.norm(s) <= Nmax) + 1
    expected_nz = len(sols)
    zok = len(triv) == exp and len(nz) == expected_nz
    ok &= zok
    line += " | zero-control: trivial=%d expected=%d nonzero=%d %s" % (len(triv), exp, len(nz), "OK" if zok else "FAIL")
    dt = time.time() - t0
    line += " time=%.1fs" % dt
    say(line)
    for s in sorted(prim):
        if any(R.norm(v) != 1 for v in s):
            say("   PRIMITIVE NON-UNIT:", s)
    if R.name == "gauss":
        for s in sorted(sols):
            say("   GAUSS HIT:", s)
    return dict(p=p, Nmax=Nmax, S=len(S), hits=len(sols), prim=len(prim), ok=ok, time=dt)


# ----------------------------------------------------------------------------------------------- sector, window

def sector_and_all(R, Nmax):
    assert R.name == "gauss"
    allel = R.elements(Nmax)
    sector = [e for e in allel if e[0] > 0 and e[1] >= 0]
    # every nonzero element has exactly one associate in the sector
    S = set(sector)
    for e in allel:
        k = sum(1 for u in R.units if R.mul(u, e) in S)
        assert k == 1, ("sector is not a fundamental domain", e, k)
    assert 4 * len(sector) == len(allel)
    sector = sorted(((a, b, a * a + b * b) for a, b in sector), key=lambda t: (t[2], t[0], t[1]))
    allt = sorted(((a, b, a * a + b * b) for a, b in allel), key=lambda t: (t[2], t[0], t[1]))
    return sector, allt


def min_ny_table(Nmax, p):
    """tbl[nx] = least ny >= 1 with 4 ny^p >= nx^p (exact)."""
    tbl = [0] * (Nmax + 1)
    ny = 1
    for nx in range(1, Nmax + 1):
        t = nx ** p
        while 4 * ny ** p < t:
            ny += 1
        assert ny == 1 or 4 * (ny - 1) ** p < t
        tbl[nx] = ny
    return tbl


# ----------------------------------------------------------------------------------------------- Method C (sieve)

def sqrt_m1(q):
    rs = [r for r in range(q) if (r * r + 1) % q == 0]
    assert len(rs) == 2
    return rs[0]


def method_C(R, p, L, triple, parity=False, nplant=0, seed=1, Nmax=None, mutant=None):
    assert R.name == "gauss"
    t0 = time.time()
    if Nmax is None:
        Nmax = nmax_exact(L, p)
    for q in triple:
        assert q % (4 * p) == 1 and all(q % d for d in range(2, math.isqrt(q) + 1)), q
    sector, allt = sector_and_all(R, Nmax)
    say("C p=%d N_max=%d |F|=%d |all|=%d triple=%s parity=%s" % (p, Nmax, len(sector), len(allt), triple, parity))
    # six homomorphisms a + b i -> a + b r mod q, r^2 = -1
    homs = []
    for q in triple:
        r = sqrt_m1(q)
        if mutant == "badroot" and q == triple[2]:
            r = (r + 1) % q  # MUTANT: not a square root of -1, so a + b i -> a + b r is not a ring map
        homs.append((q, r))
        homs.append((q, q - r))
    ptab = {}
    isneg = {}
    for q in triple:
        pt = [pow(v, p, q) for v in range(q)]
        P = set(pt)
        assert len(P) == 1 + (q - 1) // p
        neg = [False] * q
        for v in P:
            neg[(-v) % q] = True
        ptab[q] = pt
        isneg[q] = neg

    def res(a, b):
        return tuple(ptab[q][(a + b * r) % q] for q, r in homs)

    # Z table: exact p-th powers of every element with N <= Nmax, Z = 0 included
    ztab = {(0, 0): [((0, 0), 0)]}
    for a, b, n in allt:
        ztab.setdefault(R.power((a, b), p), []).append(((a, b), n))
    # hom-check: phi(w^p) == phi(w)^p mod q for EVERY w in the table and all six maps. This is the property the
    # residue filter relies on (a solution has -(phi(X)^p + phi(Y)^p) = phi(Z^p) = phi(Z)^p in P_q); the trivial
    # (X, -X, 0) control cannot see a wrong root r, this check can.
    hom_bad = 0
    for a, b, n in allt:
        w = R.power((a, b), p)
        for q, r in homs:
            if (w[0] + w[1] * r) % q != ptab[q][(a + b * r) % q]:
                hom_bad += 1
    say("   hom-check: %d elements x %d maps, failures=%d %s" % (len(allt), len(homs), hom_bad,
                                                                   "OK" if hom_bad == 0 else "FAIL"))
    # Y buckets keyed by the first two residues, norm-sorted inside
    q1 = triple[0]
    buckets = {}
    for a, b, n in allt:
        rr = res(a, b)
        bk = buckets.setdefault((rr[0], rr[1]), ([], []))
        bk[0].append(n)
        bk[1].append((a, b, rr[2], rr[3], rr[4], rr[5]))
    P1 = sorted(set(ptab[q1]))
    allowed = {rx: [ry for ry in P1 if isneg[q1][(rx + ry) % q1]] for rx in P1}
    tbl = min_ny_table(Nmax, p)
    q2, q3 = triple[1], triple[2]
    n2, n3 = isneg[q2], isneg[q3]

    planted = {}
    if nplant:
        rng = random.Random(seed)
        idx = list(range(len(sector)))
        rng.shuffle(idx)
        for i in idx:
            if len(planted) >= nplant:
                break
            xa, xb, xn = sector[i]
            if xn < 50:
                continue
            rx = res(xa, xb)
            cand = []
            for ry0 in allowed[rx[0]]:
                for ry1 in allowed[rx[1]]:
                    bk = buckets.get((ry0, ry1))
                    if not bk:
                        continue
                    lo = bisect.bisect_left(bk[0], tbl[xn])
                    hi = bisect.bisect_right(bk[0], xn)
                    for j in range(lo, hi):
                        ya, yb, h2, h2b, h3, h3b = bk[1][j]
                        if (n2[(rx[2] + h2) % q2] and n2[(rx[3] + h2b) % q2] and n3[(rx[4] + h3) % q3]
                                and n3[(rx[5] + h3b) % q3]):
                            cand.append((ya, yb, bk[0][j]))
            cand = [c for c in cand if 1 < c[2] < xn and (c[0], c[1]) != (-xa, -xb)
                    and R.norm(R.gcd((xa, xb), (c[0], c[1]))) == 1]
            # N(Y) < N(X) strictly: with equal norms the swapped pair (Y, X) would also hit the planted key
            if parity:
                cand = [c for c in cand if not ((xa + xb) % 2 == 0 and (c[0] + c[1]) % 2 == 0)]
            if not cand:
                continue
            ya, yb, yn = rng.choice(cand)
            x13, y13 = R.power((xa, xb), p), R.power((ya, yb), p)
            key = (-(x13[0] + y13[0]), -(x13[1] + y13[1]))
            assert key not in ztab
            planted[key] = ((xa, xb), (ya, yb))
            ztab[key] = [("PLANT", -1)]
        if len(planted) < nplant:
            say("   only %d residue-valid coprime planted pairs exist in this domain (asked %d)" % (len(planted), nplant))
        if not planted:
            say("   PLANT TEST VACUOUS: no residue-valid coprime pair with 1 < N(Y) < N(X) in this domain")
    t1 = time.time()

    sols = []
    plant_hits = []
    pairs_bucket = 0
    survivors = 0
    parity_cut = 0
    for xa, xb, xn in sector:
        ny_lo = tbl[xn]
        rx = res(xa, xb)
        r2, r2b, r3, r3b = rx[2], rx[3], rx[4], rx[5]
        xeven = (xa + xb) % 2 == 0
        x13 = None
        for ry0 in allowed[rx[0]]:
            for ry1 in allowed[rx[1]]:
                bk = buckets.get((ry0, ry1))
                if bk is None:
                    continue
                bn, bd = bk
                lo = bisect.bisect_left(bn, ny_lo)
                hi = bisect.bisect_right(bn, xn)
                if lo >= hi:
                    continue
                pairs_bucket += hi - lo
                for j in range(lo, hi):
                    ya, yb, h2, h2b, h3, h3b = bd[j]
                    if not (n2[(r2 + h2) % q2] and n2[(r2b + h2b) % q2] and n3[(r3 + h3) % q3]
                            and n3[(r3b + h3b) % q3]):
                        continue
                    if parity and xeven and (ya + yb) % 2 == 0:
                        parity_cut += 1
                        continue
                    survivors += 1
                    if x13 is None:
                        x13 = R.power((xa, xb), p)
                    y13 = R.power((ya, yb), p)
                    need = (-(x13[0] + y13[0]), -(x13[1] + y13[1]))
                    zs = ztab.get(need)
                    if zs is None:
                        continue
                    yn = bn[j]
                    for z, zn in zs:
                        if z == "PLANT":
                            plant_hits.append(((xa, xb), (ya, yb)))
                        elif zn <= yn:
                            z13 = R.power(z, p) if z != (0, 0) else (0, 0)
                            assert x13[0] + y13[0] + z13[0] == 0 and x13[1] + y13[1] + z13[1] == 0
                            sols.append(((xa, xb), (ya, yb), z))
    t2 = time.time()
    triv = [s for s in sols if s[2] == (0, 0)]
    nontriv = [s for s in sols if s[2] != (0, 0)]
    exp_triv = set(((a, b), (-a, -b), (0, 0)) for a, b, n in sector)
    triv_ok = set(triv) == exp_triv and len(triv) == len(exp_triv)
    if parity:
        # with the parity filter on, trivial (X, -X, 0) pairs with X divisible by 1+i are cut (both X, Y even)
        exp_triv = set(s for s in exp_triv if (s[0][0] + s[0][1]) % 2)
        triv_ok = set(triv) == exp_triv and len(triv) == len(exp_triv)
    plant_ok = sorted(plant_hits) == sorted(planted.values())
    say("C p=%d triple=%s parity=%s: bucket_pairs=%d survivors=%d parity_cut=%d solutions=%d "
        "trivial(X,-X,0)=%d expected=%d %s nontrivial=%d | planted %d reported %d %s | setup %.1fs search %.1fs" % (
            p, triple, parity, pairs_bucket, survivors, parity_cut, len(sols), len(triv), len(exp_triv),
            "OK" if triv_ok else "FAIL", len(nontriv), len(planted), len(plant_hits), "OK" if plant_ok else "FAIL",
            t1 - t0, t2 - t1))
    if not plant_ok:
        say("   planted:", sorted(planted.values()))
        say("   reported:", sorted(plant_hits))
    for s in nontriv:
        say("   NONTRIVIAL:", s, "primitive" if R.primitive(s) else "")
    return dict(sols=set(sols), triv_ok=triv_ok and hom_bad == 0, plant_ok=plant_ok, nontriv=len(nontriv), F=len(sector),
                time=t2 - t0)


# ----------------------------------------------------------------------------------------------- Method W (window)

def method_W(R, p, L, Nmax=None):
    assert R.name == "gauss"
    t0 = time.time()
    if Nmax is None:
        Nmax = nmax_exact(L, p)
    sector, allt = sector_and_all(R, Nmax)
    M = 1 << (L // 2 + 8)
    pw = []
    inv = {}
    for a, b, n in allt:
        v = R.power((a, b), p)
        k = v[0] * M + v[1]
        assert k not in inv
        inv[k] = ((a, b), n)
        pw.append(k)
    zinv = dict(inv)
    zinv[0] = ((0, 0), 0)
    Zset = frozenset(zinv)
    norms = [t[2] for t in allt]
    tbl = min_ny_table(Nmax, p)
    sols = []
    pairs = 0
    for xa, xb, xn in sector:
        v = R.power((xa, xb), p)
        px = v[0] * M + v[1]
        lo = bisect.bisect_left(norms, tbl[xn])
        hi = bisect.bisect_right(norms, xn)
        pairs += hi - lo
        neg = -px
        for s in Zset.intersection(map(neg.__sub__, pw[lo:hi])):
            z, zn = zinv[s]
            y, yn = inv[neg - s]
            if zn <= yn:
                x13 = v
                y13 = R.power(y, p)
                z13 = R.power(z, p) if z != (0, 0) else (0, 0)
                assert x13[0] + y13[0] + z13[0] == 0 and x13[1] + y13[1] + z13[1] == 0
                sols.append(((xa, xb), y, z))
    dt = time.time() - t0
    triv = [s for s in sols if s[2] == (0, 0)]
    nontriv = [s for s in sols if s[2] != (0, 0)]
    exp_triv = set(((a, b), (-a, -b), (0, 0)) for a, b, n in sector)
    ok = set(triv) == exp_triv and len(triv) == len(exp_triv)
    say("W p=%d N_max=%d |F|=%d window_pairs=%d solutions=%d trivial(X,-X,0)=%d expected=%d %s nontrivial=%d "
        "time=%.1fs" % (p, Nmax, len(sector), pairs, len(sols), len(triv), len(exp_triv), "OK" if ok else "FAIL",
                        len(nontriv), dt))
    for s in nontriv:
        say("   NONTRIVIAL:", s, "primitive" if R.primitive(s) else "")
    return dict(sols=set(sols), ok=ok, nontriv=len(nontriv))


def raw_small(R, p, Nmax):
    """No sector, no window, no residue filter: all (X, Y, Z), N(Z) <= N(Y) <= N(X) <= Nmax, X, Y != 0, Z any,
    then normalised to X in the sector. For comparison with C and W at small Nmax."""
    sector, allt = sector_and_all(R, Nmax)
    sec = set((a, b) for a, b, n in sector)
    ztab = {(0, 0): [((0, 0), 0)]}
    for a, b, n in allt:
        ztab.setdefault(R.power((a, b), p), []).append(((a, b), n))
    out = set()
    for xa, xb, xn in allt:
        if (xa, xb) not in sec:
            continue
        x13 = R.power((xa, xb), p)
        for ya, yb, yn in allt:
            if yn > xn:
                continue
            y13 = R.power((ya, yb), p)
            for z, zn in ztab.get((-(x13[0] + y13[0]), -(x13[1] + y13[1])), []):
                if zn <= yn:
                    out.add(((xa, xb), (ya, yb), z))
    return out


# ----------------------------------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["B", "A", "C", "W", "small"])
    ap.add_argument("--ring", default="gauss", choices=["gauss", "eis"])
    ap.add_argument("--L", type=int, required=True)
    ap.add_argument("--p", default=None, help="comma list of primes, or lo-hi (primes in range)")
    ap.add_argument("--plant", type=int, default=None, help="B: seed for one planted fake table entry")
    ap.add_argument("--triple", default=None)
    ap.add_argument("--parity", action="store_true")
    ap.add_argument("--nplant", type=int, default=0)
    ap.add_argument("--mutant", default=None, choices=["drop", "nopi", "badroot"],
                    help="deliberately broken run: the matching control must FAIL")
    ap.add_argument("--xpart", default="0/1", help="B: i/n runs x over elements i, i+n, ...")
    ap.add_argument("--nmax", type=int, default=None, help="C/W/small: override N_max (controls only)")
    a = ap.parse_args()
    R = Ring(a.ring)
    if "-" in a.p:
        lo, hi = map(int, a.p.split("-"))
        ps = primes_list(lo, hi)
    else:
        ps = [int(v) for v in a.p.split(",")]
    say("fermat_gauss %s ring=%s L=%d p=%s" % (a.cmd, a.ring, a.L, ps))
    bad = 0
    for p in ps:
        Nmax = nmax_exact(a.L, p)
        say("p=%d N_max=%d (N_max^p <= 2^%d < (N_max+1)^p checked)" % (p, Nmax, a.L))
        if a.cmd == "B":
            r = method_B(R, p, a.L, plant_seed=a.plant, xpart=tuple(int(v) for v in a.xpart.split("/")),
                         mutant=a.mutant)
            bad += (not r["ok"]) + (R.name == "gauss" and r["nontriv"] > 0)
        elif a.cmd == "A":
            r = method_A(R, p, a.L, mutant=a.mutant)
            bad += (not r["ok"]) + (R.name == "gauss" and r["hits"] > 0)
        elif a.cmd == "C":
            triple = tuple(int(v) for v in a.triple.split(","))
            r = method_C(R, p, a.L, triple, parity=a.parity, nplant=a.nplant, Nmax=a.nmax, mutant=a.mutant)
            bad += (not r["triv_ok"]) + (not r["plant_ok"]) + (r["nontriv"] > 0)
        elif a.cmd == "W":
            r = method_W(R, p, a.L, Nmax=a.nmax)
            bad += (not r["ok"]) + (r["nontriv"] > 0)
        elif a.cmd == "small":
            n = a.nmax
            triple = tuple(int(v) for v in a.triple.split(","))
            raw = raw_small(R, p, n)
            c = method_C(R, p, a.L, triple, Nmax=n)["sols"]
            w = method_W(R, p, a.L, Nmax=n)["sols"]
            same = raw == c == w
            say("small p=%d N_max=%d raw=%d C=%d W=%d identical=%s" % (p, n, len(raw), len(c), len(w), same))
            bad += not same
    say("RESULT bad=%d" % bad)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
