"""Is `build` in Floor.lean the matrix of certify_2x2_iv.py? Runs the script's own X_iv over the whole numbers, with one number in place of
each of 1/2, i, e^{i phi/8}, e^{-i phi/8}, e^{0.2 i}, e^{-0.2 i} and m, and compares all 4 x 256 entries with Lean's, at three points.
usage: tie.py CERTIFY_SCRIPT write Tie.lean ; then lake env lean Tie.lean > LOG ; then tie.py CERTIFY_SCRIPT check LOG"""
import ast, json, random, sys
src = open(sys.argv[1], encoding="utf8").read()
fn = next(n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == "X_iv"); code = ast.get_source_segment(src, fn)
assert code.count("0.5") == 10, code.count("0.5")
rnd = random.Random(1220); points = [[rnd.randrange(10**8, 10**9) for _ in range(7)] for _ in range(3)]
def script(i, j, H, J, f, fb, u, uc, m):
    class Matrix(dict):
        def __init__(self, a, b): super().__init__({(x, y): 0 for x in range(a) for y in range(b)})
    class iv:  # what the script asks of interval arithmetic
        matrix = Matrix
        mpf = staticmethod(lambda s: {"0.2": "eps", "0.7": m}[s])
        mpc = staticmethod(lambda re, im: {0: re, 1: J}[im])
    class Phi:
        def __init__(s, sign=1): s.sign = sign
        def __neg__(s): return Phi(-s.sign)
        def __truediv__(s, k): assert k == 8; return ("phi/8", s.sign)
    cexp = lambda t: {("phi/8", 1): f, ("phi/8", -1): fb, "eps": u}[t]; cconj = lambda z: {u: uc, 1: 1}[z]
    env = {"iv": iv, "cexp": cexp, "cconj": cconj, "N": 16, "L": 4, "H": H}; exec(code.replace("0.5", "H"), env)
    X = env["X_iv"](i, j, Phi()); return [X[a, b] for a in range(16) for b in range(16)]
if sys.argv[2] == "write":
    out = """import Floor
open Witness
/- Written by tie.py: the entries of `build` at whole numbers, to be compared with the script's own loop. -/
def entries (h J f fb u uc m : ℤ) (i j : Fin 2) : List ℤ :=
  (List.finRange 8).flatMap fun s => (List.finRange 2).flatMap fun p => (List.finRange 8).flatMap fun r =>
    (List.finRange 2).map fun q => build h J f fb u uc m i j (s, p) (r, q)
"""
    for p in points:
        for i in range(2):
            for j in range(2): out += "#eval IO.println (toString (entries " + " ".join(map(str, p)) + f" {i} {j}))\n"
    open(sys.argv[3], "w", encoding="utf8", newline="\n").write(out)
else:
    txt = open(sys.argv[3], encoding="utf8").read(); lists = [json.loads("[" + x.split("]")[0] + "]") for x in txt.split("[")[1:]]
    want = [script(i, j, *p) for p in points for i in range(2) for j in range(2)]; assert len(lists) == 12 and all(len(l) == 256 for l in lists), len(lists)
    bad = sum(a != b for l, w in zip(lists, want) for a, b in zip(l, w)); print(f"{12*256} entries compared, {sum(x != 0 for w in want for x in w)} of them not 0: {bad} differ")
    sys.exit(bad != 0)
