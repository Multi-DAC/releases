"""Control (e): |P| counted a second way, independent of core7's enumeration and dedupe dict. 2026-12-15, lane uncond7.

1. Lattice count by the divisor-sum formula: #{nonzero c + d w : N <= X} = 6 * sum_{d <= X} chi(d) floor(X/d),
   chi the non-trivial character mod 3 (r(n) = 6 sum_{d | n} chi(d) for the form c^2 - cd + d^2).
   So the number of non-unit bases with N(a) <= X is L(X) - 6.
2. a -> a^m is gcd(m, 6)-to-1 on non-units (a^m = c^m iff c = z a, z a 6th root of unity with z^m = 1), so
   |P_m| = (L(X_m) - 6) / gcd(m, 6). For m = 7 this is the whole 7th-power part, the dominant term.
3. |P| = 6 + |P_7| + |U_{m >= 8} P_m minus P_7|: the union for m >= 8 is built exactly here with its own power routine
   (repeated multiplication), and each of its values is tested for being a 7th power of a non-unit (norm must be an
   integer 7th power n^7 with n <= 2^21; then every c + d w of norm n is tried).
Usage: python -I count7.py [LOGN]   (default 147)"""
import sys, math, time
import numpy as np


def L(X):
    d = np.arange(1, X + 1, dtype=np.int64)
    chi = np.where(d % 3 == 1, 1, np.where(d % 3 == 2, -1, 0))
    return int(6 * np.sum(chi * (X // d)))


def mul(x, y):
    a, b = x; c, e = y
    return (a * c - b * e, b * c + (a - b) * e)


def nrm(x):
    return x[0] * x[0] - x[0] * x[1] + x[1] * x[1]


def pw(x, k):
    v = (1, 0)
    for _ in range(k):
        v = mul(v, x)
    return v


def points(n):
    """All c + d w with norm exactly n."""
    out = []
    r = math.isqrt(4 * n // 3) + 1
    for d in range(-r, r + 1):
        disc = 4 * n - 3 * d * d
        if disc < 0:
            continue
        s = math.isqrt(disc)
        if s * s != disc:
            continue
        for c2 in {d + s, d - s}:
            if c2 % 2 == 0:
                out.append((c2 // 2, d))
    return out


def main():
    LOGN = int(sys.argv[1]) if len(sys.argv) > 1 else 147
    B = 2 ** LOGN
    t0 = time.time()
    kmax = 0
    while 3 ** (kmax + 1) <= B:
        kmax += 1
    kmax = min(kmax, 92)
    Ms = [k for k in range(7, kmax + 1) if all(k % d for d in range(7, k))]
    X = {}
    for m in Ms:
        x = 1
        while (x + 1) ** m <= B:
            x += 1
        X[m] = x
    print(f"LOGN={LOGN} kmax={kmax} M={Ms}")
    per = {}
    for m in Ms:
        nb = L(X[m]) - 6
        per[m] = (X[m], nb, nb // math.gcd(m, 6), nb % math.gcd(m, 6))
        print(f"  m={m:2d} X={X[m]:8d} non-unit bases (formula) {nb:9d}  |P_m| = {nb // math.gcd(m, 6)} (remainder {nb % math.gcd(m, 6)})")
    P7 = per[7][2]
    rest = set()
    for m in Ms:
        if m == 7:
            continue
        r = math.isqrt(4 * X[m] // 3) + 2
        for c in range(-r, r + 1):
            for d in range(-r, r + 1):
                n = nrm((c, d))
                if 2 <= n <= X[m]:
                    rest.add(pw((c, d), m))
    ov = 0
    for v in rest:
        n = nrm(v)
        t = round(n ** (1 / 7))
        root = next((s for s in (t - 1, t, t + 1) if s >= 2 and s ** 7 == n), None)
        if root is None or root > X[7]:
            continue
        if any(pw(p, 7) == v for p in points(root)):
            ov += 1
    total = 6 + P7 + len(rest) - ov
    print(f"|P_7| (formula) = {P7}; |U_(m>=8) P_m| (exact set) = {len(rest)}; overlap with P_7 = {ov}")
    print(f"|P| = 6 + {P7} + {len(rest)} - {ov} = {total}   ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
