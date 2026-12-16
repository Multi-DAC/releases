"""Mutants for C1 of s56_44m.py (S_K == definition): (i) build_S(..., mutant=True) drops a = 7 from S_9 (the script's
own mutant); (ii) build_S with c restricted to units. C1 must report a difference for each. LOGB4 = 56.
Usage: python -I s56_44m_c1mut.py  (cwd = checks2/)"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import beal_44m as M
from s56_44m import elements, inS

LOGB4 = 56; lim2 = 1 << (LOGB4 // 2 + 4)
X = 1
while X * X < lim2: X += 1
E = elements(X)
D = {K: {s for s in E if inS(s, K, lim2) is not None} for K in M.CLASSES}
for name, build in (("a=7 dropped from S_9", lambda K: M.build_S(K, lim2, mutant=True)),
                    ("c = 1 only", None)):
    if build is None:
        orig = M.elements_list; M.elements_list = lambda X: [(1, 0)]
        try: S = {K: set(M.build_S(K, lim2)) for K in M.CLASSES}
        finally: M.elements_list = orig
    else:
        S = {K: set(build(K)) for K in M.CLASSES}
    diff = [(K, len(D[K] - S[K])) for K in M.CLASSES if S[K] != D[K]]
    print(f"[MUTANT {name}] C1 S_K == definition for all K: {not diff}; classes differing (K, missing): {diff}")
