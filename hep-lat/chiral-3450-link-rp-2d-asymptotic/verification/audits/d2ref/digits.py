import numpy as np
from math import erfc, exp, sqrt, pi
for L in [128, 256]:
    k = 2*np.pi*np.arange(L)/L
    lam = 4*np.sin(k[:,None]/2)**2 + 4*np.sin(k[None,:]/2)**2; lam[0,0] = np.inf
    print(L, "%.9f" % ((1/lam).sum()/L**2 - np.log(L)/(2*np.pi)))
# where does the trivial tail bound erfc(x) <= e^{-x^2}/sqrt2 start to hold (x = pi sqrt(b/2))?
for b in [0.01, 0.05, 0.1, 0.13, 0.2]:
    x = pi*sqrt(b/2); print("b=%.2f erfc=%.4e pair=%.4e trivial<=pair %s" % (b, erfc(x), exp(-x*x)/sqrt(2), erfc(x) <= exp(-x*x)/sqrt(2)))
