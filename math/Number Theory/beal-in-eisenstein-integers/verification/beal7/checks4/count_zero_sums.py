"""Exact count of domain pairs (search7 kinds, i <= j where tri) with X + Y = 0, to account for the 'extra hits on
planted sums' in plant_N147_s1 (five planted pairs have Z = 0, so every such pair is reported). Usage: python -I count_zero_sums.py"""
import sys, os, json
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(here))
import core7 as C
vals, _ = C.build_P(147, verbose=False)
pos, zero, _ = C.split_parts(vals)
pidx = {v: i for i, v in enumerate(pos)}
zidx = {v: i for i, v in enumerate(zero)}
n = {"PP": 0, "PN": 0, "PZ": 0, "ZZ": 0}
for i, X in enumerate(pos):            # PN: Y = conj(pos[j]) = -X  <=>  pos[j] = conj(-X)
    j = pidx.get(C.conj((-X[0], -X[1])))
    if j is not None and i <= j:
        n["PN"] += 1
for i, X in enumerate(zero):
    j = zidx.get((-X[0], -X[1]))
    if j is not None and i <= j:
        n["ZZ"] += 1
# PP and PZ: B(X) > 0 and B(Y) >= 0, so X + Y = 0 is impossible
tot = sum(n.values())
d = json.load(open(os.path.join(here, "plant_N147_s1.json")))["plant"]
z0 = [r for r in d["planted"] if r[3]["Z"] == [0, 0]]
print(f"domain pairs with X + Y = 0: {n} total {tot}; planted pairs with Z = 0: {len(z0)}; "
      f"so X + Y = 0 pairs NOT themselves planted: {tot - len(z0)}; run's extra hits on planted sums: "
      f"{d['extra_hits_on_planted_sums']}; extra hits not explained by Z = 0: {d['extra_hits_on_planted_sums'] - (tot - len(z0))}")
