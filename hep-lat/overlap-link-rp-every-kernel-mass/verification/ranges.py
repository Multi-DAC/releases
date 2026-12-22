"""For each even length 2L (L = a+1+c): the m in (0,2) for which some split (a,c) has BOTH f < 0 and p^(a+1) q^c < 1 (no conformal point met on the way from the free field to alpha = pi/2)."""
import numpy as np
m = np.linspace(.0005,1.9995,3999); p = (1-m)**2; q = (3-m)**2; k = 2-m
def f(a,c): return 1-p**(2*a)-q**(2*c)+(k*k+1)**2*(p**a*q**c)**2+2*k*k*p**a*q**c
for L in (3,4,5,6,8,12,20,40,80):
    both = np.zeros(len(m),bool); only = both.copy()
    for c in range(1,L-1):
        a = L-1-c; g = f(a,c) < 0; only |= g; both |= g & (p**(a+1)*q**c < 1)
    def rng(b):
        i = np.flatnonzero(b)
        return "none" if not len(i) else f"{m[i[0]]:.4f} to {m[i[-1]]:.4f}, holes {int(i[-1]-i[0]+1-len(i))}"
    print(f"{2*L:3d}x1  f<0: {rng(only)} | both: {rng(both)}")
