"""For each kernel-mutant run: the planted pairs the mutation can reach (predicted from the pair's indices and hash
wraps alone) against the planted pairs actually missing. Missing must be a subset of reachable; reachable-but-found
pairs are ones whose mutated hash read still landed on a set bit (bitmap density ~0.0039). Usage: python -I mutant_predict.py"""
import json, os
here = os.path.dirname(os.path.abspath(__file__))
CH, TPB, nP = 2048, 256, 4210887   # chunk, threads per block (search7.py), |Pos| (run_N147_final.log)


def reach(name, kind, i, j, r):
    if name == "droptile":
        if kind != "PN" or i // CH != 1000:
            return False
        c0 = 1000 * CH
        gx = (nP - c0 + TPB - 1) // TPB
        return j >= c0 + (gx - 1) * TPB
    if name == "rowoff":
        return kind != "ZZ" and i > 4000000
    if name == "wrapadd":
        return r["wrap"][3]
    raise ValueError(name)


for name in ("droptile", "rowoff", "wrapadd"):
    f = os.path.join(here, f"kmut_{name}_N147_s1.json")
    if not os.path.exists(f):
        print(name, "no json"); continue
    p = json.load(open(f))["plant"]
    R = {(k, i, j) for k, i, j, r in p["planted"] if reach(name, k, i, j, r)}
    M = {(m[0], m[1], m[2]) for m in p["missing_list"]}
    if p["missing"] != len(M):   # missing_list holds the first 5000 only
        print(f"{name}: reachable planted {len(R)}; missing {p['missing']} (list truncated to {len(M)}); of the listed "
              f"{len(M)}: within reachable {len(M & R)}, outside reachable {len(M - R)}; reachable but still found "
              f">= {len(R) - p['missing']} (count only)")
        continue
    print(f"{name}: reachable planted {len(R)}; missing {len(M)}; missing within reachable {len(M & R)}; "
          f"missing outside reachable {len(M - R)}; reachable but still found {len(R - M)}")
