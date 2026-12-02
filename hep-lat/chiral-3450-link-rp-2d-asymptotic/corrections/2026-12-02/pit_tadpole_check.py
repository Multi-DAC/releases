"""F2 repair check (refute2 F2): the tadpole alone. Clawd, 2026-12-02.
 T-par:  t(-p, -k) = t(p, k) and b(-p, -k) = b(p, k) pointwise, each diagram alone, trace over both polarisations.
 Mutants: t(-p, k) and t(p, -k) must differ from t(p, k) somewhere (else T-par is blind).
 T-deg:  the tadpole's degree -1 part vanishes: |p| t(p, k) -> 0 as p -> 0 at fixed small k.
 T-grad: T(k) = int t d^2p/(2pi)^2 is even and (T(k) - T(0))/|k|^2 stays bounded along a ray, so grad T = O(|k|).
"""
import math
import numpy as np
import pit_kernel as pk
from pit_R_of_k import axis_nodes

e0, e1 = (1.0 + 0j, 0j), (0j, 1.0 + 0j)


def tb(P0, P1, k0, k1):
    t0, b0 = pk.q_density(P0, P1, k0, k1, a=e0, parts=True)
    t1, b1 = pk.q_density(P0, P1, k0, k1, a=e1, parts=True)
    return t0 + t1, b0 + b1


def at(p0, p1, k0, k1):
    t, b = tb(np.array([p0]), np.array([p1]), k0, k1)
    return float(t[0]), float(b[0])


rng = np.random.default_rng(11)
wt = wb = 0.0
for trial in range(200):
    sc = 10.0 ** rng.uniform(-3, 0)
    p = rng.uniform(-math.pi, math.pi, size=2) * (sc if trial % 2 else 1.0)
    k = rng.uniform(-1, 1, size=2) * sc
    t, b = at(p[0], p[1], k[0], k[1])
    tm, bm = at(-p[0], -p[1], -k[0], -k[1])
    wt = max(wt, abs(t - tm) / max(1.0, abs(t)))
    wb = max(wb, abs(b - bm) / max(1.0, abs(b)))
print(f"T-par: tadpole worst rel diff {wt:.2e}, bubble {wb:.2e}  {'PASS' if max(wt, wb) < 1e-10 else 'FAIL'}")
mx1 = mx2 = 0.0
for trial in range(50):
    p = rng.uniform(-1, 1, size=2)
    k = rng.uniform(-1, 1, size=2)
    t, _ = at(p[0], p[1], k[0], k[1])
    t1, _ = at(-p[0], -p[1], k[0], k[1])
    t2, _ = at(p[0], p[1], -k[0], -k[1])
    mx1 = max(mx1, abs(t - t1)); mx2 = max(mx2, abs(t - t2))
print(f"  mutants: max |t(p,k) - t(-p,k)| = {mx1:.3e}, max |t(p,k) - t(p,-k)| = {mx2:.3e}")

print("T-deg: t(p, k) at k = 1e-3 (0.8, 0.6), p = r (cos 1.1, sin 1.1)")
for r in (1e-2, 1e-4, 1e-6, 1e-8):
    t, _ = at(r * math.cos(1.1), r * math.sin(1.1), 0.8e-3, 0.6e-3)
    print(f"  r={r:.0e}: t = {t:+.9f}   r*t = {r * t:+.3e}")


def Tint(k0, k1, n=12, sigma=0.15, chunk=48):
    n0, w0 = axis_nodes([0.0], n, sigma)
    n1, w1 = axis_nodes([0.0], n, sigma)
    tot = 0.0
    for i in range(0, n0.size, chunk):
        P0, P1 = np.meshgrid(n0[i:i + chunk], n1, indexing="ij")
        t, _ = tb(P0, P1, k0, k1)
        tot += float(np.sum(w0[i:i + chunk, None] * w1[None, :] * t))
    return tot / (4 * math.pi ** 2)


T0 = Tint(0.0, 0.0)
print(f"T-grad: T(0) = {T0:.12f}; (T(k) - T(0))/|k|^2 on the (0.8, 0.6) ray")
for kk in (0.2, 0.1, 0.05, 0.025):
    Tk = Tint(0.8 * kk, 0.6 * kk)
    Tmk = Tint(-0.8 * kk, -0.6 * kk)
    print(f"  |k|={kk}: (T(k)-T(0))/k^2 = {(Tk - T0) / kk ** 2:+.6f}   T(k)-T(-k) = {Tk - Tmk:+.2e}")
