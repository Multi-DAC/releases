"""checks2 / item 2 for S3: an omega-bearing planted control for gpu_pairs.py mode r2 at LOGN = 110.
gpu_pairs.main() runs unchanged except that both build_P calls (A = sixth powers, B = P>=6) are wrapped to return a
slice of the full list around the control's a and b.

  Cr2 (omega-bearing, N = 7^30 = 2^84.2): from 1 + w = -w^2 times lam^30, lam = 3 + w:
      (lam^5)^6 + (w lam^3)^10 = (-w lam^6)^5, combo (1, 1), e = 5
Mutant r181: residues at the second prime (q = 181) computed with r + 1 -> must lose Cr2 and keep the rational control.
Usage: python -I gpu_ctl_r2.py [--mut r181] [--win W]
"""
import sys, os, inspect, time, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import gpu_pairs as G

args = sys.argv[1:]
MUT = args[args.index('--mut') + 1] if '--mut' in args else ''
WIN = int(args[args.index('--win') + 1]) if '--win' in args else 2000
emul, epow = G.emul, G.epow
lam = (3, 1)                      # N(lam) = 7
a = epow(lam, 30)                 # (lam^5)^6
b = emul((0, 1), a)               # w lam^30 = (w lam^3)^10
t = epow(emul((0, -1), epow(lam, 6)), 5)   # (-w lam^6)^5 = -w^2 lam^30
assert (a[0] + b[0], a[1] + b[1]) == t and G.enorm(lam) == 7
rat = (1 << 24, 0)

orig_build = G.build_P
INFO = {}
def build_slice(E0, LOGN, only=None):
    full = orig_build(E0, LOGN, only)
    idx = {v: i for i, v in enumerate(full)}
    keep = set()
    for name, v in (('Cr2a', a), ('Cr2b', b), ('rat', rat)):
        if v not in idx: continue
        i = idx[v]
        INFO[(only, name)] = i
        keep.update(range(max(0, i - WIN), min(len(full), i + WIN)))
    INFO[(only, 'full')] = len(full)
    return [full[i] for i in sorted(keep)]
G.build_P = build_slice
hits = []
orig_egcd = G.egcd
def rec(x, y):
    hits.append((tuple(x), tuple(y))); return orig_egcd(x, y)
G.egcd = rec
if MUT == 'r181':
    src = inspect.getsource(G.residues)
    old = "t = (re % q + (im % q) * r) % q"
    assert old in src
    exec(compile(src.replace(old, "t = (re % q + (im % q) * (r + (q == 181))) % q"), "<m>", "exec"), G.__dict__)
outdir = os.path.join(HERE, 'gpu_out_r2_' + (MUT or 'base')); os.makedirs(outdir, exist_ok=True); os.chdir(outdir)
sys.argv = ['gpu_pairs.py', 'r2', '110']
G.main()
f_c = (a, b) in hits
f_r = (rat, rat) in hits
print(f"--- gpu_ctl_r2 mutant={MUT or 'none'}: rows {INFO}")
print(f"  Cr2 omega-bearing N(a) = 2^{G.enorm(a).bit_length()-1}.. a = {a}, b = {b}: found {f_c}")
print(f"  rational 16^6 + 2^24 = 32^5: found {f_r}")
json.dump({"mut": MUT, "Cr2": f_c, "rat": f_r}, open(os.path.join(HERE, f"gpu_ctl_r2_{MUT or 'base'}.json"), "w"))
