"""Lane s1to7 (2026-12-15): largest norms among S6's planted controls D1 (checks2/s56_44p.py controls(110)).
Imports checks2/s56_44p.py unchanged and reads its control list; prints the count (must be 2655) and the largest
N(x^4), N(y^4), N(W) with W = x^4 + y^4, in log2, with the control's tag and class K."""
import sys, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'checks2'))
sys.path.insert(0, os.path.dirname(HERE))
import s56_44p as S
P = S.P
exp = S.controls(110)
n = sum(len(v) for v in exp.values())
print("controls", n)
best_t, best_W = (0, None), (0, None)
over = 0
for K, d in exp.items():
    for (x, y), tag in d.items():
        nt = max(P.enorm(x), P.enorm(y)) ** 4
        W = P.eadd(P.epow(x, 4), P.epow(y, 4)); nW = P.enorm(W)
        if nt >= 1 << 110: over += 1
        if nt > best_t[0]: best_t = (nt, (K, x, y, tag))
        if nW > best_W[0]: best_W = (nW, (K, x, y, tag))
print(f"largest N(x^4) or N(y^4): 2^{math.log2(best_t[0]):.4f} at {best_t[1]}")
print(f"largest N(W): 2^{math.log2(best_W[0]):.4f} at {best_W[1]}")
print("controls with a term of norm >= 2^110:", over)
