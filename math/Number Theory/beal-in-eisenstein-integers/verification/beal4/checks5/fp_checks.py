"""Lane s1to7 (2026-12-15), CPU only (torch on device 'cpu'; no GPU is touched).
[G] dtypes in gpu_pairs.main()'s GPU loop: the residue tensors are built by gpu_pairs.residues (unchanged) and the
    loop's two expressions (l.184, l.192) are evaluated on CPU tensors of the same dtype, for both modes' primes.
    Prints dtype of every tensor and the largest |sa*TA + sb*TB| possible (2q - 2) vs 2^31.
    Planted fault: the same expression with TA cast to float32 must print a floating dtype.
[R] exact_root at the norms the code reaches, beyond what CHECKS2 [2] drew (n < 2^110):
    gpu_pairs.exact_root, e = 4, 5, 6, on true e-th powers with norm in [2^111, 2^112) (a + b with N(a), N(b) < 2^110
    has N < 2^112), every element of the largest norm below 2^112 for each e plus random ones;
    beal_44p.exact_root, e = 2, norm in [2^55, 2^57) (alpha_A of a box candidate: |s+-(A)| < 2^28.5 gives N < 2^57).
    Mutant: guess round(n ** (1/e)) replaced by round(float32(n) ** (1/e)) (CHECKS2's root_f32) must miss some.
Usage: python -I fp_checks.py
"""
import sys, os, math, random, types
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import numpy as np, torch
import gpu_pairs as G
import beal_44p as P

print("[G] GPU loop dtypes (gpu_pairs.py l.157-194), evaluated on device cpu")
for mode, primes in (('45', G.split_primes(12, 16)), ('r2', G.split_primes(60, 12))):
    re = np.array([3, -2**55, 2**54 + 7], dtype=np.int64); im = np.array([5, 2**53, -9], dtype=np.int64)
    TA = G.residues(re, im, primes); TB = G.residues(re, im, primes, power=5 if mode == '45' else 1)
    ta, tb = torch.from_numpy(TA[0]), torch.from_numpy(TB[0])
    qmax = max(q for q, r in primes)
    for sa, sb in ((1, 1), (-1, 1), (1, -1)):
        x = sa * ta[:, None] + sb * tb[None, :]
        res0 = torch.remainder(x, primes[0][0])
        tab = torch.zeros(primes[0][0], dtype=torch.bool)
        ii, jj = torch.nonzero(tab[res0] | True, as_tuple=True)
    print(f"  mode {mode}: primes {primes[0][0]}..{qmax}; TA dtype {ta.dtype}, sum dtype {x.dtype}, remainder dtype {res0.dtype} "
          f"(min {int(res0.min())}), nonzero index dtype {ii.dtype}; largest |sa*TA+sb*TB| <= 2*{qmax}-2 = {2*qmax-2} < 2^31: {2*qmax-2 < 2**31}")
xf = torch.from_numpy(TA[0]).to(torch.float32)[:, None] + tb[None, :]
print(f"  PLANTED float32 TA: sum dtype {xf.dtype}, floating {xf.dtype.is_floating_point}")

def elems_of_norm(N):
    out = []
    bmax = math.isqrt(4 * N // 3) + 1
    for b in range(-bmax, bmax + 1):
        d = 4 * N - 3 * b * b
        if d < 0: continue
        r = math.isqrt(d)
        if r * r == d:
            for s in (r, -r):
                if (b + s) % 2 == 0:
                    a = (b + s) // 2
                    if a * a - a * b + b * b == N: out.append((a, b))
    return sorted(set(out))

def elem_near(N, rng):
    """a random element with norm in [N/2, N]"""
    while True:
        b = rng.randint(-math.isqrt(4 * N // 3), math.isqrt(4 * N // 3))
        d = 4 * N - 3 * b * b
        if d <= 0: continue
        s = rng.randint(-math.isqrt(d), math.isqrt(d))
        if (b + s) % 2: s += 1
        a = (b + s) // 2
        n = a * a - a * b + b * b
        if N // 2 <= n <= N and n > 0: return (a, b)

def test(fn, e, lo_bits, hi_bits, rng, nrand=2000, do_edge=True):
    Xe = int(round(2.0 ** (hi_bits / e))) + 2            # largest norm with X^e < 2^hi, fixed by exact integers
    while Xe ** e >= (1 << hi_bits): Xe -= 1
    assert (Xe + 1) ** e >= (1 << hi_bits)
    lo = 1 << lo_bits
    edge = []
    N = Xe
    while do_edge and not edge: edge = elems_of_norm(N); N -= 1
    xs = edge + [elem_near(Xe, rng) for _ in range(nrand)]
    xs = [x for x in xs if lo <= G.enorm(x) ** e < (1 << hi_bits)]
    miss = sum(1 for x in xs if (lambda r: r is None or G.epow(r, e) != G.epow(x, e))(fn(G.epow(x, e), e)))
    return len(xs), len(edge), miss

def f32(mod, new="n = enorm(v); r = round(float(np.float32(n)) ** (1.0 / e))"):
    src = open(mod.__file__, encoding='utf-8').read()
    old = "n = enorm(v); r = round(n ** (1.0 / e))"
    assert src.count(old) == 1
    m = types.ModuleType(mod.__name__ + '_f32'); m.__file__ = mod.__file__
    exec(compile(src.replace(old, new), mod.__file__, 'exec'), m.__dict__)
    return m

rng = random.Random(1215)
print("[R] exact_root at the norms reached")
Gm, Pm = f32(G), f32(P)
Go = f32(G, "n = enorm(v); r = round(n ** (1.0 / e)) + 2")   # guess off by 2: outside the +-1 window
for e in (4, 5, 6):
    n, ne, miss = test(G.exact_root, e, 111, 112, rng)
    n2, _, miss2 = test(Gm.exact_root, e, 111, 112, random.Random(1215 + e))
    n3, _, miss3 = test(Go.exact_root, e, 111, 112, random.Random(1315 + e))
    print(f"  gpu_pairs e={e}, N(v) in [2^111, 2^112): tested {n} (edge elements {ne}), misses {miss}; MUTANT f32 misses {miss2} of {n2}; MUTANT off2 misses {miss3} of {n3}")
n, ne, miss = test(P.exact_root, 2, 55, 57, rng, 5000)
n2, _, miss2 = test(Pm.exact_root, 2, 55, 57, random.Random(1217), 5000)
print(f"  beal_44p e=2, N(v) in [2^55, 2^57): tested {n} (edge elements {ne}), misses {miss}; MUTANT f32 misses {miss2} of {n2}")
n, ne, miss = test(P.exact_root, 2, 109, 110, rng, 2000, do_edge=False)
print(f"  beal_44p e=2, N(v) in [2^109, 2^110) (the known defect, perfect_exponents only): tested {n}, misses {miss}")
print("DONE")
