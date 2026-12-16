"""Recount S5's 'pairs tested' per class K (the log's total 1536000 is suspiciously round)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import beal_44m as m
LOGB4 = 110
lim2 = 1 << (LOGB4 // 2 + 4)
B4 = 1 << LOGB4
tot = 0
for K in m.CLASSES:
    S = m.build_S(K, lim2)
    n = 0
    for s1 in S:
        for s2 in S:
            if (s1[0] - s2[0]) % 2 or (s1[1] - s2[1]) % 2: continue
            x = ((s2[0] - s1[0]) // 2, (s2[1] - s1[1]) // 2)
            y = ((s1[0] + s2[0]) // 2, (s1[1] + s2[1]) // 2)
            if x == (0, 0) or y == (0, 0): continue
            if m.enorm(x)**4 >= B4 or m.enorm(y)**4 >= B4: continue
            n += 1
    tot += n
    print(K, len(S), n)
print("total", tot)
