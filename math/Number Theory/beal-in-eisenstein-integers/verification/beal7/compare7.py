"""Control (d): compare the GPU search's P and ordered solution set with brute7.py's, exactly.
Usage: python -I compare7.py GPU_JSON BRUTE_JSON"""
import sys, json

g = json.load(open(sys.argv[1]))
b = json.load(open(sys.argv[2]))
Pg = {tuple(v) for v in g["Plist"]}
Pb = {tuple(v) for v in b["Plist"]}
Sg = {tuple(map(tuple, s)) for s in g["ordered_solution_set"]}
Sb = {tuple(map(tuple, s)) for s in b["solutions"]}
print(f"LOGN gpu {g['logn']} brute {b['logn']}; mutant '{g['mutant']}' nofam {g['nofam']}")
print(f"|P|: gpu {len(Pg)} brute {len(Pb)}; only-gpu {len(Pg - Pb)} only-brute {len(Pb - Pg)}")
print(f"ordered solutions: gpu {len(Sg)} brute {len(Sb)}; only-gpu {len(Sg - Sb)} only-brute {len(Sb - Sg)}")
for s in sorted(Sb - Sg)[:5]:
    print("  missed by gpu:", s)
for s in sorted(Sg - Sb)[:5]:
    print("  extra in gpu:", s)
print("IDENTICAL" if Pg == Pb and Sg == Sb else "DIFFERENT")
