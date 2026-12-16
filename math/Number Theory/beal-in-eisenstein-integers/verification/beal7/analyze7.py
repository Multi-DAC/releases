"""Describe the exact hits of a search7 result: the reduced shape of each non-primitive solution.
For a hit X + Y = Z let g = gcd(X, Y) (then g | Z); the reduced triple (X/g, Y/g, Z/g) is primitive. Shapes are grouped
by the norms of the reduced triple and the exponent sets of the representations. Usage: python -I analyze7.py RESULT_JSON"""
import sys, os, json, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core7 as C


def div(x, g):
    n = C.enorm(g)
    t = C.emul(x, C.conj(g))
    assert t[0] % n == 0 and t[1] % n == 0
    return (t[0] // n, t[1] // n)


R = json.load(open(sys.argv[1]))
shapes = collections.Counter()
ex = {}
for h in R["hits"]:
    X, Y, Z = tuple(h["X"]), tuple(h["Y"]), tuple(h["Z"])
    g = C.egcd(X, Y)
    x, y, z = div(X, g), div(Y, g), div(Z, g)
    key = (tuple(sorted((C.enorm(x), C.enorm(y)))) + (C.enorm(z),),
           tuple(sorted({m for _, m in h["repX"]})), tuple(sorted({m for _, m in h["repY"]})),
           tuple(sorted({m for _, m in h["repZ"]})))
    shapes[key] += 1
    ex.setdefault(key, (h["repX"][0], h["repY"][0], h["repZ"][0], [list(x), list(y), list(z)]))
agg = collections.Counter()
for k, c in shapes.items():
    agg[k[0]] += c
print(f"by reduced norms (N(x/g), N(y/g) sorted, N(z/g)): {dict(agg.most_common())}; total {sum(agg.values())}")
print(f"{len(R['hits'])} hits (enumeration domain), {len(shapes)} shapes: (N(x/g), N(y/g), N(z/g)), exps X, Y, Z: count; example")
for k, c in shapes.most_common():
    print(f"  {k}: {c}; e.g. reps {ex[k][:3]}, reduced {ex[k][3]}")
