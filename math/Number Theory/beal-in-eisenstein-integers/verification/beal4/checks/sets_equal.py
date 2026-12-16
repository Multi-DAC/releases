"""Set equality (not just equal counts) between each engine's small-bound result and its independent brute force.
S6 is compared by cmp_44p.py (it needs the region filter). Run from anywhere: python -I checks/sets_equal.py"""
import json, os
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def L(f): return json.load(open(os.path.join(D, f)))
def T(v): return tuple(T(x) for x in v) if isinstance(v, list) else v
def report(tag, A, B):
    print(f"{tag}: engine {len(A)}, brute {len(B)}, equal {A == B}; engine-only {sorted(A - B)[:2]}; brute-only {sorted(B - A)[:2]}")
    return A == B
ok = True
# S1: (a, b, c) with a + b = c; the order of a and b is immaterial
can1 = lambda t: (tuple(sorted(t[:2])), t[2])
for N in (40, 50):
    ok &= report(f"S1 N{N}", {can1(T(t)) for t in L(f"result_E7_N{N}.json")["primitive"]},
                 {can1(T(t)) for t in L(f"brute_E7_N{N}.json")["primitive"]})
# S2: [op, e, u, v]; for '+' the order of u and v is immaterial
def can2(h):
    op, e, u, v = T(h)
    return (op, e, tuple(sorted([u, v]))) if op == '+' else (op, e, (u, v))
for N in (40, 56):
    ok &= report(f"S2 N{N}", {can2(h) for h in L(f"result_R1_N{N}.json")["all_hits"]},
                 {can2(h) for h in L(f"brute_r1_N{N}.json")["hits"]})
# S3, S7: [combo, e, a, b]
ok &= report("S3 r2 N50", set(map(T, L("result_gpu_r2_N50.json")["all_hits"])), set(map(T, L("brute_gpu_r2_N50.json")["hits"])))
ok &= report("S7 45 N44", set(map(T, L("result_gpu_45_N44.json")["all_hits"])), set(map(T, L("brute_gpu_45_N44.json")["hits"])))
# S4: unordered pairs {x, y}
ok &= report("S4 B6 lemma-free, all pairs", set(map(T, L("result_55_B6_allS.json")["all_pairs"])), set(map(T, L("brute_55_B6_all.json")["primitive_pairs"])))
for B in (6, 8):
    ok &= report(f"S4 B{B} primitive", set(map(T, L(f"result_55_B{B}.json")["primitive_pairs"])), set(map(T, L(f"brute_55_B{B}.json")["primitive_pairs"])))
# S5: lemma-free engine vs brute, all pairs
for B in (24, 32):
    ok &= report(f"S5 B{B} lemma-free", set(map(T, L(f"result_44m_B{B}_allS.json")["all_pairs"])), set(map(T, L(f"brute_44m_B{B}.json")["all_pairs"])))
print("ALL EQUAL" if ok else "MISMATCH")
