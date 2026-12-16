"""Clawd's quick checks on run_N147_final.json (2026-12-15): my own high-norm planted controls, norm range, omega-bearing
hits, and X + Y = Z exactly for every hit. Arg: path to the run json."""
import json, sys, math

d = json.load(open(sys.argv[1]))
hits = d["hits"]

def norm(v):
    a, b = v
    return a * a - a * b + b * b

def conj(v):
    a, b = v
    return (a - b, -b)

def canon_pair(X, Y):
    """All images of the unordered pair {X, Y} under conj (swap is handled by using a frozenset)."""
    return {frozenset([tuple(X), tuple(Y)]), frozenset([conj(X), conj(Y)])}

pairs = set()
bad = 0
for h in hits:
    X, Y, Z = h["X"], h["Y"], h["Z"]
    if (X[0] + Y[0], X[1] + Y[1]) != tuple(Z):
        bad += 1
    pairs.add(frozenset([tuple(X), tuple(Y)]))
print("hits", len(hits), "X+Y=Z failures", bad)

mx = max(max(norm(h["X"]), norm(h["Y"]), norm(h["Z"])) for h in hits)
print("largest term norm in hits: 2^%.3f" % math.log2(mx))
omega = sum(1 for h in hits if any(v[1] != 0 for v in (h["X"], h["Y"], h["Z"])))
print("hits with a non-rational term:", omega)
big = sum(1 for h in hits if max(norm(h["X"]), norm(h["Y"]), norm(h["Z"])) > 2 ** 110)
print("hits with a term of norm > 2^110:", big)

# My planted controls (not in the lane's code): non-primitive, near the top of the range, not in the excluded family
# X + zX = -z^2 X (z = w, w^2), since here Y = X.
controls = {
    "2^70 + 2^70 = 2^71 (norm 2^142)": ((2 ** 70, 0), (2 ** 70, 0), (2 ** 71, 0)),
    "(2w)^70 + (2w)^70 = (2w^2)^71 (norm 2^142)": ((0, 2 ** 70), (0, 2 ** 70), (0, 2 ** 71)),
    "NEGATIVE: 2^70 + w 2^70 = -w^2 2^70 is the excluded family, so it must be MISSING":
        ((2 ** 70, 0), (0, 2 ** 70), (2 ** 70, 2 ** 70)),
}
for name, c in controls.items():
    if c is None:
        continue
    X, Y, Z = c
    assert (X[0] + Y[0], X[1] + Y[1]) == Z
    found = any(fs in pairs for fs in canon_pair(X, Y))
    print("control", name, "FOUND" if found else "MISSING", "| norm Z = 2^%.1f" % math.log2(norm(Z)))
