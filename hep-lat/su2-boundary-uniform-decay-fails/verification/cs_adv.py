# Adversarial test of the Cauchy-Schwarz layer elimination: min over ALL (s1,s2,s3) of h3 - heff(s1).
# The C-S step claims min_{s2,s3} h3(s1,s2,s3) >= heff(s1) for every s1, i.e. this global min is >= 0.
import sys, numpy as np
from scipy.optimize import minimize
src = open(sys.argv[1], encoding='utf-8').read().split('# ---------- data from the certificate')[0]
sys.argv = [sys.argv[1], 'unused', 'unused']
exec(src)
rng2 = np.random.default_rng(1213)
def nr(X): return X / np.linalg.norm(X, axis=-1, keepdims=True)
def f(x):
    X = x.reshape(3, 12, 4); Q = nr(X)
    val = h3_q(Q) - heff_q(Q[0])
    G = h3_grad(Q); G[0] -= heff_grad(Q[0])
    nX = np.linalg.norm(X, axis=-1, keepdims=True)
    return val, ((G - np.sum(G * Q, -1, keepdims=True) * Q) / nX).ravel()
res = []
starts = [rng2.normal(size=(3, 12, 4)) for _ in range(40)]
# structured starts: slice 1 random, slices 2,3 flat (identity), and slices 2,3 = slice 1
for _ in range(10):
    a1 = rng2.normal(size=(12, 4)); I = np.tile([1., 0, 0, 0], (12, 1))
    starts += [np.stack([a1, I, I]), np.stack([a1, a1, a1]), np.stack([a1, 0.5*(a1/np.linalg.norm(a1,axis=-1,keepdims=True))+0.5*I, I])]
for X0 in starts:
    r = minimize(f, X0.ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-12, 'ftol': 1e-16})
    Q = nr(r.x.reshape(3, 12, 4))
    hor1 = float(np.sum(2 - 2 * plaq_dot(Q[0])))
    val_m = h3_matrix(Q) - heff_matrix(Q[0])
    res.append((val_m, hor1))
res.sort()
print('starts', len(starts))
print('min over all (s1,s2,s3) of h3 - heff(s1), matrix re-eval, 5 lowest (value, slice-1 curvature sum):')
for v, h in res[:5]: print(f'  {v:+.3e}   hor1={h:.4e}')
print('most negative found:', f'{res[0][0]:+.3e}', '(C-S step holds on this search iff >= -1e-12)')
