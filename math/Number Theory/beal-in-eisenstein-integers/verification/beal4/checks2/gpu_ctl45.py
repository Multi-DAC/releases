"""checks2 / items 2, 3, 5: planted controls for S7 (gpu_pairs.py mode 45) at LOGN = 110, run through gpu_pairs.main()
unchanged except that build_P(6, 110) is wrapped to return a slice of the full A list (rows around each control's W);
B (all v with N(v)^5 < 2^110, 15,215,058 elements), primes, tables, combos and the GPU loop are the script's own.

Controls (each a non-primitive solution x^4 = s*W + u, W in P>=6, u = +-v^5):
  C0 (script's own, sa=+1, rational): 2^21 + (-16)^5 = 32^4
  C1 (sa=-1, rational):  16^6 + 64^4 = 32^5,  i.e. x^4 = v^5 - W with W = 2^24, v = 32, x = 64
  C2 (sa=-1, omega-bearing, divisible by a split prime in use, N(W) = 37^20 = 2^104.2): from 1 + w = -w^2 times lam^20,
      N(lam) = 37:  (lam^5)^4 + (w lam^2)^10 = (-w lam^4)^5
  C3 (sa=+1, omega-bearing, non-unit, N(x^4) = 3^36): from 1 + (-w) = 1 - w times (-w)^84 (1-w)^35:
      ((1-w)^9)^4 = (1-w)^35 + ((-w)^17 (1-w)^7)^5,  W = ((1-w)^5)^7
Mutants (source-level, applied to a copy of main() in memory; beal4 files untouched):
  drop_m1   combos = [(1, 1)] only         -> must lose C1 and C2 (the sa = -1 arrangement x^4 + W = v^5)
  zero37    0 removed from the e=4 table at the second prime (q = 37) -> must lose C2 (x^4 = 0 there), keep C0, C1
  r61       residues at the third prime (q = 61) computed with r + 1 -> must lose the omega-bearing controls C2, C3
Usage: python -I gpu_ctl45.py [--mut NAME] [--win W]
"""
import sys, os, inspect, time, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import gpu_pairs as G
import torch

args = sys.argv[1:]
MUT = args[args.index('--mut') + 1] if '--mut' in args else ''
WIN = int(args[args.index('--win') + 1]) if '--win' in args else 1500
emul, epow = G.emul, G.epow
W_ = (0, 1)
def neg(x): return (-x[0], -x[1])

# lam with N = 37 lying in the ideal (37, w - r) that the script uses for q = 37
q37, r37 = [p for p in G.split_primes(12, 16) if p[0] == 37][0]
lam = (7, 3) if (7 + 3 * r37) % 37 == 0 else (4, -3)
assert G.enorm(lam) == 37 and (lam[0] + lam[1] * r37) % 37 == 0
one_m_w = (1, -1)
CTL = {
    'C0': dict(sa=1, W=(1 << 21, 0), u=(-(1 << 20), 0), x=(32, 0)),
    'C1': dict(sa=-1, W=(1 << 24, 0), u=(1 << 25, 0), x=(64, 0)),
    'C2': dict(sa=-1, W=epow(emul(W_, epow(lam, 2)), 10), u=epow(neg(emul(W_, epow(lam, 4))), 5), x=epow(lam, 5)),
    'C3': dict(sa=1, W=epow(epow(one_m_w, 5), 7), u=epow(emul(epow(neg(W_), 17), epow(one_m_w, 7)), 5), x=epow(one_m_w, 9)),
}
for k, c in CTL.items():
    t = (c['sa'] * c['W'][0] + c['u'][0], c['sa'] * c['W'][1] + c['u'][1])
    assert t == epow(c['x'], 4), k
    c['NW'] = G.enorm(c['W'])

orig_build = G.build_P
SLICE = {}
def build_slice(E0, LOGN, only=None):
    full = orig_build(E0, LOGN, only)
    idx = {v: i for i, v in enumerate(full)}
    keep = set()
    for k, c in CTL.items():
        i = idx[c['W']]          # KeyError = the control's W is not in the script's A
        SLICE[k] = i
        keep.update(range(max(0, i - WIN), min(len(full), i + WIN)))
    SLICE['fullA'] = len(full)
    return [full[i] for i in sorted(keep)]
G.build_P = build_slice

hits = []
orig_egcd = G.egcd
def rec_egcd(a, b):
    hits.append((tuple(a), tuple(b)))
    return orig_egcd(a, b)
G.egcd = rec_egcd

class TorchProxy:
    def __init__(self): self.pairs = 0
    def __getattr__(self, n): return getattr(torch, n)
    def remainder(self, x, q):
        if x.dim() == 2: self.pairs += x.numel()
        return torch.remainder(x, q)
TP = TorchProxy()
G.torch = TP

def mutate_main(old, new):
    src = inspect.getsource(G.main)
    assert old in src, old
    exec(compile(src.replace(old, new), "<mutant main>", "exec"), G.__dict__)
def mutate_res(old, new):
    src = inspect.getsource(G.residues)
    assert old in src, old
    exec(compile(src.replace(old, new), "<mutant residues>", "exec"), G.__dict__)
if MUT == 'drop_m1':
    mutate_main("combos = [(1, 1), (-1, 1)]", "combos = [(1, 1)]")
elif MUT == 'zero37':
    mutate_main("if mutant and e == 4 and k == 0: t = ~t", "if e == 4 and q == 37: t[0] = False")
elif MUT == 'r61':
    mutate_res("t = (re % q + (im % q) * r) % q", "t = (re % q + (im % q) * (r + (q == 61))) % q")
elif MUT:
    sys.exit("unknown mutant")

outdir = os.path.join(HERE, 'gpu_out_' + (MUT or 'base'))
os.makedirs(outdir, exist_ok=True); os.chdir(outdir)
sys.argv = ['gpu_pairs.py', '45', '110']
t0 = time.time()
G.main()
nA = sum(1 for _ in [0])  # placeholder
print(f"--- gpu_ctl45 mutant={MUT or 'none'} win={WIN}: full |A| = {SLICE['fullA']}, control rows in full A: "
      f"{ {k: SLICE[k] for k in CTL} }")
found = {}
for k, c in CTL.items():
    found[k] = (c['W'], c['u']) in hits
    print(f"  {k} sa={c['sa']:+d} N(W)=2^{c['NW'].bit_length()-1}.. W={c['W']} u={c['u']}: found {found[k]}")
print(f"  first-pass pairs counted at torch.remainder: {TP.pairs}")
json.dump({"mut": MUT, "win": WIN, "fullA": SLICE['fullA'], "rows": {k: SLICE[k] for k in CTL}, "found": found,
           "pairs": TP.pairs, "hits": len(hits)}, open(os.path.join(HERE, f"gpu_ctl45_{MUT or 'base'}.json"), "w"))
print("gpu_ctl45 DONE", time.strftime("%H:%M:%S"), f"{time.time()-t0:.0f}s")
