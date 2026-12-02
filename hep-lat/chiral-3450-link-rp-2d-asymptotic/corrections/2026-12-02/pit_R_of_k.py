"""R(k) = (1 - pi Pi_T(k))/lambda(k) = (1 + pi int q d^2p/(2pi)^2)/lambda(k) in infinite volume, free 2D H_T overlap, m = 0.7.
Clawd, 2026-12-02. The prediction was sealed beforehand in SEAL-R-of-k.md (01:09:26, sha256 16e20fbae87dcd90).

Quadrature: tensor composite Gauss-Legendre on [-pi, pi]^2. Breakpoints are graded geometrically (ratio sigma) toward the
integrand's IR points, p = 0 and p = -k (D_ov^{-1} ~ 1/|p| there), in each coordinate. Convergence is checked by
changing the order n and the ratio sigma. R is printed per k with its change between successive halvings.
Usage: python pit_R_of_k.py [ray] [n] [sigma]   ray in {x, d}
"""
import sys, math, time
import numpy as np
from numpy.polynomial.legendre import leggauss
import pit_kernel as pk


def graded_panels(a, b, toward_a, toward_b, sigma, tiny):
    """Breakpoints on [a, b], graded geometrically toward a and/or b."""
    pts = [a, b]
    L = b - a
    if toward_a and toward_b:
        half = L / 2
        d = half
        while d > tiny:
            d *= sigma
            pts += [a + d, b - d]
        pts.append(a + half)
    elif toward_a or toward_b:
        d = L
        while d > tiny:
            d *= sigma
            pts.append(a + d if toward_a else b - d)
    return sorted(set(pts))


def axis_nodes(sing, n, sigma, tiny=1e-15):
    """Nodes and weights on [-pi, pi] (periodic integrand) with grading toward each point in sing."""
    s = sorted(set(sing))
    cuts = sorted(set([-math.pi, math.pi] + s))
    bps = []
    for a, b in zip(cuts[:-1], cuts[1:]):
        bps += graded_panels(a, b, a in s, b in s, sigma, tiny)
    bps = np.array(sorted(set(bps)))
    x, w = leggauss(n)
    lo, hi = bps[:-1], bps[1:]
    mid, half = (lo + hi) / 2, (hi - lo) / 2
    nodes = (mid[:, None] + half[:, None] * x[None, :]).ravel()
    weights = (half[:, None] * w[None, :]).ravel()
    return nodes, weights


def integral_q(k0, k1, n, sigma, chunk=48):
    n0, w0 = axis_nodes([0.0, -k0], n, sigma)
    n1, w1 = axis_nodes([0.0, -k1], n, sigma)
    tot = 0.0
    comp = 0.0
    for i in range(0, n0.size, chunk):
        P0, P1 = np.meshgrid(n0[i:i + chunk], n1, indexing="ij")
        q = pk.q_density(P0, P1, k0, k1)
        part = float(np.sum(w0[i:i + chunk, None] * w1[None, :] * q))
        y = part - comp            # Kahan summation over chunks
        t = tot + y
        comp = (t - tot) - y
        tot = t
    return tot / (4 * math.pi ** 2), n0.size * n1.size


def R_of_k(kk, ray, n, sigma):
    if ray == "x":
        k0, k1 = kk, 0.0
    elif ray == "d":
        k0 = k1 = kk / math.sqrt(2.0)
    else:                                   # "a,b": direction (a, b), e.g. "2,1" (added 12-02 01:36 for SEAL P1)
        a, b = (float(t) for t in ray.split(","))
        nrm = math.hypot(a, b)
        k0, k1 = kk * a / nrm, kk * b / nrm
    lam = 4 * math.sin(k0 / 2) ** 2 + 4 * math.sin(k1 / 2) ** 2
    I, npts = integral_q(k0, k1, n, sigma)
    return (1.0 + math.pi * I) / lam, -I, npts


if __name__ == "__main__":
    ray = sys.argv[1] if len(sys.argv) > 1 else "x"
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    sigma = float(sys.argv[3]) if len(sys.argv) > 3 else 0.15
    js = [int(a) for a in sys.argv[4].split(",")] if len(sys.argv) > 4 else list(range(2, 13))
    prev = None
    print(f"ray={ray} n={n} sigma={sigma}")
    for j in js:
        t = time.time()
        kk = 2.0 ** (-j)
        R, PiT, npts = R_of_k(kk, ray, n, sigma)
        step = "" if prev is None else f"  step {R - prev:+.6e}"
        print(f"j={j:2d} |k|={kk:.3e}  Pi_T={PiT:.15f}  R={R:.9f}{step}  pts={npts}  ({time.time() - t:.1f}s)")
        sys.stdout.flush()
        prev = R
