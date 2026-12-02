"""Interval certificate for c_f(H_T) at m = 0.7 (Track 1 closeout, item 1a; Clawd, 2026-12-02).

c_f(H_T) := -(1/4pi^2) int_{[-pi,pi]^2} ln[(1 + b_T/w_T)/2] d^2k            (LANE1-Z-LEMMA l.35, section 8)

Free H_T kernel (LANE1-Z-LEMMA section 8): b = sum_mu (1 - cos k_mu) - m, s^2 = sum_mu sin^2 k_mu,
n = (2+b)^2 + s^2, b_T = (b(2+b) + s^2)/n, |s_T| = 2|s|/n, w_T = sqrt(b_T^2 + s_T^2).

Algebra used (each identity is checked numerically below):
  A := b^2 + s^2,  B := (2+b)^2 + s^2 = n,  u := b(2+b) + s^2,  v := sqrt(A B).
  w_T = sqrt(A/B), b_T/w_T = u/v, and v^2 = u^2 + 4 s^2 (so v >= |u|).
  g := -ln[(1 + b_T/w_T)/2] = ln(2v/(v+u))            form P, valid where v + u > 0 (all k != 0)
                            = ln(v(v-u)/(2 s^2))       form N, valid where s != 0 (v+u = 4s^2/(v-u))
Both forms are enclosed on every box where they are defined, and the enclosures are intersected.

g depends on k only through x = 1 - cos k0, y = 1 - cos k1, and it is symmetric under k_mu -> -k_mu and k0 <-> k1.
So c_f = (1/pi^2) int_{[0,pi]^2} g, computed over boxes i <= j of an N x N grid, with weight 2 off the diagonal.

Rigour: numpy float64 interval arithmetic. Every +,-,*,/,sqrt result is widened outward by one ulp (IEEE
round-to-nearest is within half an ulp). The libm values cos and log are widened by 1e-13 absolute, which is
orders of magnitude above numpy's documented errors (a few ulp). The box edges are the exact reals i pi/N.
The float edge differs from them by < 1e-15, which the cos widening absorbs. The final sum gets a 1e-9 relative
margin for float summation (numpy pairwise sums per row, then N row sums; refuter round 1 put the real error near
2e-12). A random sample of boxes is cross-checked against mpmath at 50 digits.

The box [0,h]^2 contains k = 0, where g has a log singularity. It is bounded analytically:
  on it u < 0 (checked by intervals), so g = ln(v(v-u)/2) - ln s^2;
  sin k >= (2/pi) k on [0, pi/2] gives s^2 >= (4/pi^2)(k0^2 + k1^2);
  [0,h]^2 lies in the quarter disc of radius R = h sqrt2 <= 1, where -ln r^2 >= 0, so
  int_{[0,h]^2} -ln(k0^2+k1^2) <= (pi/2)(R^2/2 - R^2 ln R).
Lower bound on that box: g >= 0, because (1 + b_T/w_T)/2 <= 1.
"""
import sys, math, time
import numpy as np

M = 0.7   # the float is 0.69999999999999995559 < 7/10; the 1e-13 edge slack absorbs it (refuter round 1)
UP, DN = np.inf, -np.inf


def wid(lo, hi):
    return np.nextafter(lo, DN), np.nextafter(hi, UP)


class I:
    """Interval over numpy arrays, outward-rounded."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        self.lo = np.asarray(lo, dtype=np.float64)
        self.hi = np.asarray(hi, dtype=np.float64)

    def __add__(s, o):
        o = o if isinstance(o, I) else I(o)
        return I(*wid(s.lo + o.lo, s.hi + o.hi))
    __radd__ = __add__

    def __sub__(s, o):
        o = o if isinstance(o, I) else I(o)
        return I(*wid(s.lo - o.hi, s.hi - o.lo))

    def __rsub__(s, o):
        return I(o) - s

    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o)
        c = np.stack([s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi])
        return I(*wid(c.min(0), c.max(0)))
    __rmul__ = __mul__

    def __truediv__(s, o):
        o = o if isinstance(o, I) else I(o)
        assert np.all(o.lo > 0), "division by an interval that is not positive"
        c = np.stack([s.lo / o.lo, s.lo / o.hi, s.hi / o.lo, s.hi / o.hi])
        return I(*wid(c.min(0), c.max(0)))

    def sq(s):
        lo2, hi2 = s.lo * s.lo, s.hi * s.hi
        mx = np.maximum(lo2, hi2)
        mn = np.where((s.lo <= 0) & (s.hi >= 0), 0.0, np.minimum(lo2, hi2))
        return I(*wid(mn, mx))

    def sqrt(s):
        assert np.all(s.lo >= 0)
        return I(*wid(np.sqrt(s.lo), np.sqrt(s.hi)))

    def log(s):
        assert np.all(s.lo > 0)
        return I(np.log(s.lo) - 1e-13, np.log(s.hi) + 1e-13)


# v3 (Wren's audit, 12-02): m as an interval that contains 7/10 exactly, [fl(0.7), next float up]; the float M stays
# only in the non-rigorous midpoint and identity checks.
MI = I(M, np.nextafter(M, UP))
from fractions import Fraction
assert Fraction(float(MI.lo)) <= Fraction(7, 10) <= Fraction(float(MI.hi)), "MI does not contain 7/10"


def x_of_edges(N):
    """Enclosures of x = 1 - cos k at the exact edges k_i = i pi/N, i = 0..N (cos is decreasing on [0, pi])."""
    k = np.arange(N + 1) * (math.pi / N)
    c = np.cos(k)
    x = 1.0 - c
    lo, hi = x - 1e-13, x + 1e-13
    lo[0], hi[0] = 0.0, 0.0          # x(0) = 0 exactly
    lo[-1], hi[-1] = 2.0, 2.0        # x(pi) = 2 exactly
    return np.maximum(lo, 0.0), np.minimum(hi, 2.0)


def g_enclosure(X, Y):
    """Enclosure of g on boxes, given enclosures X, Y of x and y. Returns (lo, hi, form_used flags)."""
    b = X + Y - MI
    sx = 1.0 - (1.0 - X).sq()        # sin^2 k0 = 1 - cos^2 k0, cos k0 = 1 - x
    sy = 1.0 - (1.0 - Y).sq()
    s2 = I(np.maximum(sx.lo, 0.0), sx.hi) + I(np.maximum(sy.lo, 0.0), sy.hi)
    s2 = I(np.maximum(s2.lo, 0.0), s2.hi)
    A = b.sq() + s2
    B = (b + 2.0).sq() + s2
    u = b * (b + 2.0) + s2
    v = (A * B).sqrt()
    # v >= |u| exactly; tighten v's enclosure with it
    v = I(np.maximum(v.lo, np.maximum(u.lo, -u.hi)), v.hi)
    lo = np.full(X.lo.shape, -np.inf)
    hi = np.full(X.lo.shape, np.inf)
    # form P: ln(2v/(v+u)), needs v + u > 0
    vpu = v + u
    okP = vpu.lo > 0
    if okP.any():
        sel = okP
        vv = I(v.lo[sel], v.hi[sel]); ww = I(vpu.lo[sel], vpu.hi[sel])
        gP = (2.0 * vv / ww).log()
        lo[sel] = np.maximum(lo[sel], gP.lo); hi[sel] = np.minimum(hi[sel], gP.hi)
    # form N: ln(v(v-u)/(2 s^2)), needs s^2 > 0 and v - u > 0
    vmu = v - u
    okN = (s2.lo > 0) & (vmu.lo > 0)
    if okN.any():
        sel = okN
        vv = I(v.lo[sel], v.hi[sel]); ww = I(vmu.lo[sel], vmu.hi[sel]); ss = I(s2.lo[sel], s2.hi[sel])
        gN = (vv * ww / (2.0 * ss)).log()
        lo[sel] = np.maximum(lo[sel], gN.lo); hi[sel] = np.minimum(hi[sel], gN.hi)
    lo = np.maximum(lo, 0.0)         # g >= 0 always
    return lo, hi, okP, okN, u


def g_point(k0, k1):
    """Plain float g at a point, for the midpoint cross-check."""
    b = (1 - np.cos(k0)) + (1 - np.cos(k1)) - M
    s2 = np.sin(k0) ** 2 + np.sin(k1) ** 2
    A = b * b + s2; B = (2 + b) ** 2 + s2; u = b * (2 + b) + s2; v = np.sqrt(A * B)
    return np.where(u >= 0, np.log(2 * v / (v + u)), np.log(v * (v - u) / (2 * s2)))


def midpoint_check(N):
    k = (np.arange(N) + 0.5) * (2 * math.pi / N) - math.pi   # even N: never hits k = 0
    K0, K1 = np.meshgrid(k, k, indexing="ij")
    return g_point(K0, K1).mean()   # = (1/4pi^2) int g over the full torus


def identity_check():
    rng = np.random.default_rng(1)
    k0, k1 = rng.uniform(-math.pi, math.pi, (2, 200000))
    b = (1 - np.cos(k0)) + (1 - np.cos(k1)) - M
    s2 = np.sin(k0) ** 2 + np.sin(k1) ** 2
    n = (2 + b) ** 2 + s2
    bT = (b * (2 + b) + s2) / n; sT = 2 * np.sqrt(s2) / n; wT = np.sqrt(bT ** 2 + sT ** 2)
    g_def = -np.log((1 + bT / wT) / 2)
    A = b * b + s2; u = b * (2 + b) + s2; v = np.sqrt(A * n)
    e1 = np.max(np.abs(wT - np.sqrt(A / n)))
    e2 = np.max(np.abs(bT / wT - u / v))
    e3 = np.max(np.abs(v * v - u * u - 4 * s2) / (1 + v * v))
    e4 = np.max(np.abs(g_def - g_point(k0, k1)) / (1 + np.abs(g_def)))
    return e1, e2, e3, e4


def certify(N):
    h = math.pi / N
    xl, xh = x_of_edges(N)
    tot_hi = 0.0
    tot_lo = 0.0
    nboxes = 0
    # corner box (0,0): analytic
    X = I(xl[0:1], xh[1:2]); Y = I(xl[0:1], xh[1:2])
    b = X + Y - MI
    sx = 1.0 - (1.0 - X).sq(); s2 = I(np.maximum(sx.lo, 0), sx.hi) * 2.0
    A = b.sq() + s2; B = (b + 2.0).sq() + s2; u = b * (b + 2.0) + s2; v = (A * B).sqrt()
    assert u.hi[0] < 0, "u is not negative on the corner box"
    R = h * math.sqrt(2.0)
    assert R <= 1.0
    sup_ln = math.log(v.hi[0] * (v - u).hi[0] / 2.0) + 1e-13
    corner_hi = h * h * (sup_ln - math.log(4 / math.pi ** 2) + 1e-13) + (math.pi / 2) * (R * R / 2 - R * R * math.log(R))
    corner_hi = max(corner_hi, 0.0) * (1 + 1e-12) + 1e-300
    nboxes += 1                       # v3: corner_hi is an integral; it stays out of tot_hi (Wren's hygiene note)
    assert (2 * N + 20) * 2.0 ** -53 < 1e-10   # Higham's bound for a nonnegative float sum, far under the 1e-9 margin
    worst_width = 0.0
    for i in range(N):
        # boxes (i, j) with j >= i; box (0,0) done analytically
        j0 = i if i > 0 else 1
        js = np.arange(j0, N)
        if js.size == 0:
            continue
        X = I(np.full(js.size, xl[i]), np.full(js.size, xh[i + 1]))
        Y = I(xl[js], xh[js + 1])
        lo, hi, okP, okN, u = g_enclosure(X, Y)
        bad = ~(okP | okN)
        if bad.any():
            raise RuntimeError(f"no valid form on {bad.sum()} boxes in row {i}, e.g. j = {js[bad][:5]}")
        # v3: g >= 0 everywhere (b_T/w_T <= 1), so the lower enclosure may be clamped at 0; every summand is then
        # nonnegative, which is what the Higham bound above needs.
        lo = np.maximum(lo, 0.0)
        assert np.all(lo <= hi) and np.all(hi >= 0)
        w = np.where(js == i, 1.0, 2.0)
        tot_hi += float(np.sum(w * hi))
        tot_lo += float(np.sum(w * lo))
        worst_width = max(worst_width, float(np.max(hi - lo)))
        nboxes += js.size
    area = h * h
    # c_f = (1/pi^2) * int_{[0,pi]^2} g ; the corner term is already an integral (area included)
    hi_int = tot_hi * area + corner_hi
    lo_int = tot_lo * area
    cf_hi = hi_int / math.pi ** 2 * (1 + 1e-9)
    cf_lo = lo_int / math.pi ** 2 * (1 - 1e-9)
    return cf_lo, cf_hi, corner_hi / math.pi ** 2, worst_width, nboxes


def mp_spot_check(N, nsamp=400):
    """Containment: g at random points (mpmath, 50 digits) lies inside the numpy box enclosure."""
    import mpmath as mp
    mp.mp.dps = 50
    rng = np.random.default_rng(7)
    xl, xh = x_of_edges(N)
    fails = 0
    for _ in range(nsamp):
        i, j = sorted(int(a) for a in rng.integers(0, N, 2))
        if i == 0 and j == 0:
            continue
        X = I(np.array([xl[i]]), np.array([xh[i + 1]])); Y = I(np.array([xl[j]]), np.array([xh[j + 1]]))
        lo, hi, *_ = g_enclosure(X, Y)
        for _ in range(3):
            t0, t1 = (float(a) for a in rng.uniform(0, 1, 2))
            k0 = (mp.mpf(i) + mp.mpf(t0)) * mp.pi / N
            k1 = (mp.mpf(j) + mp.mpf(t1)) * mp.pi / N
            b = (1 - mp.cos(k0)) + (1 - mp.cos(k1)) - mp.mpf(7) / 10   # v3: exact 7/10 (Wren's audit)
            s2 = mp.sin(k0) ** 2 + mp.sin(k1) ** 2
            n = (2 + b) ** 2 + s2
            bT = (b * (2 + b) + s2) / n; sT = 2 * mp.sqrt(s2) / n; wT = mp.sqrt(bT ** 2 + sT ** 2)
            g = -mp.log((1 + bT / wT) / 2)
            if not (lo[0] <= g <= hi[0]):
                fails += 1
                print("CONTAINMENT FAIL", i, j, float(g), lo[0], hi[0])
    return fails


if __name__ == "__main__":
    t = time.time()
    print("identity check (max errors):", identity_check())
    for Nm in (512, 1024, 2048, 4096):
        print(f"midpoint N={Nm}: {midpoint_check(Nm):.10f}")
    Ns = [int(a) for a in sys.argv[1:]] or [256, 1024]
    for N in Ns:
        t1 = time.time()
        fails = mp_spot_check(N, 200)
        lo, hi, corner, ww, nb = certify(N)
        lo7 = math.floor(lo * 1e7) / 1e7   # outward decimal rounding (refuter round 1, 12-02: v1 printed hi rounded DOWN)
        hi7 = math.ceil(hi * 1e7) / 1e7
        assert lo7 <= lo and hi7 >= hi
        print(f"N={N}: raw float bounds lo = {lo!r}, hi = {hi!r}")
        print(f"N={N}: c_f in [{lo7:.7f}, {hi7:.7f}] (rounded outward)  corner box <= {corner:.2e}  worst box width {ww:.3e}  "
              f"boxes {nb}  mp containment fails {fails}  ({time.time() - t1:.1f}s)")
        sys.stdout.flush()
    print(f"total {time.time() - t:.1f}s")
