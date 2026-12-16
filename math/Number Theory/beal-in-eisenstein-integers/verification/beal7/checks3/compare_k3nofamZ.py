"""beal7chk items 2-3 (2026-12-15): compare the k3omega mutant run with run_N147_final.json and PREDICT exactly which
hits and family pairs the mutant must lose: a pair is lost iff its Z is in drop3 (B != 0, N > 2^110) AND bit h_3(Z) is
unset in the mutated k=3 bitmap (another, kept value of P can share Z's h_3 and keep the bit set). The mutant only clears
bits, so its survivors (and hits) must be a subset of the base run's.
core7 imported to rebuild P exactly as search7 does; the family-pair enumeration mirrors search7.fam_arrays.
Usage: python -I compare_k3omega.py MUTANT_JSON"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import core7 as C

t0 = time.time()
B7 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
base = json.load(open(os.path.join(B7, "run_N147_final.json")))
mut = json.load(open(sys.argv[1]))
Qs, Rs = base["Q"], base["R"]
assert mut["Q"] == Qs and mut["R"] == Rs and mut["mutant"] == "k3nofamZ"   # COPY for the k3nofamZ mutant
Q3, R3 = Qs[2], Rs[2]
vals, info = C.build_P(147, verbose=False)
pos, zero, _ = C.split_parts(vals)
TH = 1 << 110
famZ = set()
for X in vals:
    if C.enorm(X) == 1:
        continue
    for z in (C.W, C.W2):
        Y = C.emul(z, X); Z = (X[0] + Y[0], X[1] + Y[1])
        if Y in vals and Z in vals:
            famZ.add(Z)
print(f"family Z values: {len(famZ)}", flush=True)
drop = lambda v: v[1] != 0 and C.enorm(v) > TH and v not in famZ
h3 = lambda v: (v[0] + v[1] * R3) % Q3
kept_h3 = set(h3(v) for v in vals if not drop(v))
lost_Z = lambda Z: drop(Z) and h3(Z) not in kept_h3
ndrop = sum(1 for v in vals if drop(v))
ncoll = sum(1 for v in vals if drop(v) and h3(v) in kept_h3)
print(f"drop3: {ndrop} values; of these {ncoll} keep their k=3 bit through a collision with a kept value", flush=True)

key = lambda h: (h["kind"], h["i"], h["j"])
bk = {key(h): h for h in base["hits"]}; mk = {key(h): h for h in mut["hits"]}
pred_kept = {k for k, h in bk.items() if not lost_Z(tuple(h["Z"]))}
print(f"hits: base {len(bk)}, mutant {len(mk)}; lost {len(set(bk) - set(mk))}; mutant-only {len(set(mk) - set(bk))}")
print(f"PREDICTED mutant hit set: {len(pred_kept)} hits; equal to the actual mutant hit set: {pred_kept == set(mk)}")
lost = [bk[k] for k in sorted(set(bk) - set(mk))]
nlost_dropZ = sum(1 for h in lost if drop(tuple(h["Z"])))
print(f"lost hits whose Z is in drop3: {nlost_dropZ} of {len(lost)}")
lostZnorm = sorted(C.enorm(tuple(h["Z"])).bit_length() - 1 for h in lost)
print(f"lost hits: floor(log2 N(Z)) range {lostZnorm[:1]}..{lostZnorm[-1:]}; kinds",
      {kd: sum(1 for h in lost if h["kind"] == kd) for kd in ("PP", "PN", "PZ", "ZZ")})
# ordered solution counts
def orbit(h):
    X, Y, Z = tuple(h["X"]), tuple(h["Y"]), tuple(h["Z"])
    return {(X, Y, Z), (Y, X, Z), (C.conj(X), C.conj(Y), C.conj(Z)), (C.conj(Y), C.conj(X), C.conj(Z))}
ob = set().union(*[orbit(h) for h in base["hits"]]); om = set().union(*[orbit(h) for h in mut["hits"]]) if mut["hits"] else set()
print(f"ordered solutions from hits: base {len(ob)}, mutant {len(om)}, lost {len(ob - om)}")
# non-primitive classes lost (reduced triple)
print(f"mutant primitive non-unit hits: {mut['hits_primitive_nonunit']}; primitive all-unit: {mut['hits_primitive_all_unit']}")

# item 3: the planted (2w)^70 + (2w)^70 = (2w^2)^71
X70 = C.epow((0, 2), 70); Z71 = C.epow((-2, -2), 71)
assert X70 == (0, 1 << 70) and Z71 == (0, 1 << 71) and (2 * X70[0], 2 * X70[1]) == Z71
print(f"planted: X = (2w)^70 = {X70}, Z = (2w^2)^71 = {Z71}, N(Z) = 2^{C.enorm(Z71).bit_length()-1}; X in P {X70 in vals}, Z in P {Z71 in vals}")
inbase = [h for h in base["hits"] if tuple(h["X"]) == X70 and tuple(h["Y"]) == X70]
inmut = [h for h in mut["hits"] if tuple(h["X"]) == X70 and tuple(h["Y"]) == X70]
print(f"  in base hits: {len(inbase)} {[(h['kind'], h['i'], h['j'], h['repZ']) for h in inbase]}")
print(f"  Z in drop3: {drop(Z71)}; h3(Z) shared with a kept value: {h3(Z71) in kept_h3}; PREDICTED lost: {lost_Z(Z71)}; "
      f"in mutant hits: {len(inmut)}")
p8 = ((0, 128), (0, 128), (0, 256))
print(f"  (2w)^7+(2w)^7=(2w^2)^8 Z in drop3: {drop(p8[2])}; in mutant hits: "
      f"{any(tuple(h['X']) == p8[0] and tuple(h['Y']) == p8[1] for h in mut['hits'])}")

# family: predicted kernel count per kind under the mutant (mirrors search7.fam_arrays; a family pair is counted only
# after passing all four bitmaps)
posidx = {v: i for i, v in enumerate(pos)}; zeroidx = {v: i for i, v in enumerate(zero)}
kinds = [("PP", pos, "pos", True), ("PN", pos, "conj", True), ("PZ", pos, "zero", False), ("ZZ", zero, "zero", True)]
pred = {}
for name, rows, ck, tri in kinds:
    n_all = n_lost = 0
    for i, X in enumerate(rows):
        if C.enorm(X) == 1:
            continue
        for z in (C.W, C.W2):
            Y = C.emul(z, X); Z = (X[0] + Y[0], X[1] + Y[1])
            if Z not in vals:
                continue
            j = posidx.get(Y) if ck == "pos" else (posidx.get(C.conj(Y)) if ck == "conj" else zeroidx.get(Y))
            if j is None or (tri and j < i):
                continue
            n_all += 1
            n_lost += lost_Z(Z)
    pred[name] = (n_all, n_all - n_lost)
print("family per kind: expected (unmutated) / PREDICTED under mutant / mutant kernel count:")
for name in pred:
    print(f"  {name}: {pred[name][0]} / {pred[name][1]} / {mut['family_kernel'][name]}  "
          f"{'pred==kernel' if pred[name][1] == mut['family_kernel'][name] else 'PRED != KERNEL'}  "
          f"{'MATCH' if mut['family_kernel'][name] == mut['family_expected'][name] else 'MISMATCH (coverage control fires)'}")
print(f"unit control ok: {mut['unit_control_ok']}; planted (b): {mut['planted']}; survivors base {base['survivors']} mutant {mut['survivors']}")
print(f"done {time.time()-t0:.0f}s")
