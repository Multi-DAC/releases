"""D2 proof checks, v2 (Clawd, 2026-11-28; v1 kept as d2_check.v1.py/.log).

Numbers used by D2-PROOF.md v2:
  [1] v_off(beta) = Var of theta under w_off ~ exp(beta(cos t - 1) + c t^2) on (-pi, pi]; beta' v_off -> 1.
      v_off is nonincreasing in beta (association inequality); checked on the grid.
  [2] tr A = sum_{k != 0} 1/lambda(k) on the L x L torus: against (L^2/2pi) ln L (numerical) and against the
      proved bound (L^2/16)(sum_{0 < |n|_inf <= L/2} 1/|n|^2) from lambda(k) >= (4/pi^2)|k|^2.
  [3] Zflat has period 2 pi in h, because q = (3,4,5) is in Lambda_0 (9 + 16 - 25 = 0): max |Zflat[h + 2pi] - Zflat[h]|.
  [4] Hypothesis (b): (2L - 1) erfc(pi sqrt(beta'/2)) <= 1/4, and hypothesis (a): 2 sigma_R <= pi.
  [5] ln of the bound 8 L exp(-beta' pi^2/2 + 2 beta' sigma_R^2 + 8 kappa v_max tr A) (Zflat is 2 pi-periodic by [3], so its holonomy average is exact for every m).
  [6] Lemma L: the explicit Laplace upper bound Bt(beta) >= beta' v_off (must dominate the exact value; a control),
      Bt nonincreasing on beta = L^2, L even, 4..4096, and the uniform (a) and (b) for all even L >= 4, e l <= 1.
  [2] also prints the shell bound (L^2/2)(ln L + 1 - ln 2), which must dominate both tr A and the sum bound.
"""
import numpy as np
from math import erfc, sqrt, pi, log

c = 0.78  # an upper end for c_UV (measured 0.77565, not certified); Rev. 6.3
kappa = 25 / (2 * np.pi)


def v_off(beta):
    t = np.linspace(-np.pi, np.pi, 400001)
    w = np.exp(beta * (np.cos(t) - 1) + c * t ** 2)
    return np.trapezoid(t ** 2 * w, t) / np.trapezoid(w, t)


def trA(L):
    k = 2 * np.pi * np.arange(L) / L
    K0, K1 = np.meshgrid(k, k, indexing="ij")
    lam = 4 * np.sin(K0 / 2) ** 2 + 4 * np.sin(K1 / 2) ** 2
    lam[0, 0] = np.inf
    return (1 / lam).sum()


def trA_bound(L):
    n = np.arange(L) - L // 2
    N0, N1 = np.meshgrid(n, n, indexing="ij")
    r2 = (N0 ** 2 + N1 ** 2).astype(float)
    r2[r2 == 0] = np.inf
    return L ** 2 / 16 * (1 / r2).sum()


print("[1] v_off(beta), beta' = beta - 2c")
prev = None
for beta in [16, 24, 32, 64, 128, 256, 1024, 4096]:
    v = v_off(beta)
    mono = "" if prev is None else ("  nonincreasing: %s" % (v <= prev))
    print(f"  beta={beta:6d}  v_off={v:.6e}  beta'*v_off={(beta - 2 * c) * v:.6f}{mono}")
    prev = v

def Bt(beta):
    bp = beta - 2 * c
    t1 = (1 - (np.pi ** 2 / 6) * log(beta) / bp) ** -1.5
    t2 = (2 * np.pi ** 3 / 3) / sqrt(2 * np.pi) * beta ** -2.5 * np.exp(2 * np.pi ** 2 * c * log(beta) / beta)
    return (t1 + t2) / (1 - erfc(np.pi * sqrt(bp / 2)))


print("[2] tr A: numerical vs proved bound")
for L in [4, 8, 16, 32, 64, 128, 256]:
    a, b = trA(L), trA_bound(L)
    sh = L ** 2 / 2 * (np.log(L) + 1 - np.log(2))
    print(f"  L={L:4d}  trA={a:.4f}  trA/L^2 - lnL/(2pi)={a / L**2 - np.log(L) / (2 * np.pi):.6f}  "
          f"bound={b:.4f}  holds={a <= b}  bound/(L^2 lnL)={b / (L**2 * np.log(L)):.4f} (pi/8={np.pi / 8:.4f})  "
          f"shell={sh:.1f}  shell>=bound: {b <= sh}")

print("[3] Zflat periodicity (q in Lambda_0)")
q = np.array([3.0, 4.0, 5.0])
N = 6
pts = np.array([(n3, n4, (3 * n3 + 4 * n4) // 5) for n3 in range(-30, 31) for n4 in range(-30, 31)
                if (3 * n3 + 4 * n4) % 5 == 0 and abs((3 * n3 + 4 * n4) // 5) <= 30], float)
print(f"  q in Lambda_0: 3*3 + 4*4 - 5*5 = {3 * 3 + 4 * 4 - 5 * 5}")
hs = np.linspace(0, 2 * np.pi, 2001)
Zf = lambda h: np.exp(-np.pi * ((pts + q * h / (2 * np.pi)) ** 2).sum(1)).sum()
d = max(abs(Zf(h + 2 * np.pi) - Zf(h)) for h in hs)
print(f"  lattice points kept: {len(pts)}; max |Zflat[h+2pi] - Zflat[h]| = {d:.2e}")

print("[4] hypotheses (a) 2 sigma_R <= pi and (b) (2L-1) erfc(pi sqrt(beta'/2)) <= 1/4; [5] ln(bound)")
for el in [1.0, 0.3, 0.08]:
    for L in [4, 6, 8, 16, 32, 64]:
        beta = L ** 2 / el ** 2
        bp = beta - 2 * c
        vo = v_off(beta)
        sR2 = (L ** 2 - 2 * L) * vo + (2 * L - 1) / bp
        hb = (2 * L - 1) * erfc(np.pi * sqrt(bp / 2))
        vmax = max(vo, 1 / bp)
        expo = -bp * np.pi ** 2 / 2 + 2 * bp * sR2 + 8 * kappa * vmax * trA(L) + log(8 * L)
        print(f"  e l={el:4.2f} L={L:3d}  (a) 2 sigma_R={2 * sqrt(sR2):.3f} ok={2 * sqrt(sR2) <= np.pi}  "
              f"(b) {hb:.1e} ok={hb <= 0.25}  ln(E_2 bound)={expo:12.1f}")
print("[6] Lemma L: Bt(beta) >= beta' v_off; Bt nonincreasing; uniform (a), (b)")
for beta in [16, 24, 32, 64, 128, 256, 1024, 4096]:
    ex = (beta - 2 * c) * v_off(beta)
    print(f"  beta={beta:6d}  Bt={Bt(beta):.6f}  beta'*v_off={ex:.6f}  Bt>=exact: {Bt(beta) >= ex}")
Ls = np.arange(4, 4097, 2)
bs = np.array([Bt(float(L) ** 2) for L in Ls])
print(f"  Bt(L^2) nonincreasing over even L = 4..4096: {bool(np.all(np.diff(bs) <= 0))}; Bt(16) = {Bt(16.0):.6f}; "
      f"Bt(4096^2) - 1 = {bs[-1] - 1:.3e}")
sa = Bt(16.0) + 7 / (16 - 2 * c)
print(f"  (a) uniform: sigma_R^2 <= Bt(16) + 7/(16 - 2c) = {sa:.6f}; 2 sqrt = {2 * sqrt(sa):.6f} <= pi: {2 * sqrt(sa) <= np.pi}")
hb = 7 * np.exp(-np.pi ** 2 * (16 - 2 * c) / 2)
print(f"  (b) uniform: (2L - 1) erfc(.) <= 7 exp(-pi^2 (16 - 2c)/2) = {hb:.3e} <= 1/4: {hb <= 0.25}")
print("DONE")
