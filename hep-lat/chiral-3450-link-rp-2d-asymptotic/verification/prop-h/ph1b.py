"""Prop H Day 1, T2b: is T2's theta-oddness residual (1.5e-8 at field 1) quadrature, or a defect?
Re-run field 1 of T2 (same rng stream) for the unaveraged L-diamond and for Lbar at rising quadrature orders, printing
Term 1, Term 2, Term 3 separately. A defect would stay flat as n_gl_s, n_gl_k rise; quadrature falls.
Run: OPENBLAS_NUM_THREADS=1 python -B ph1b.py > out-ph1b.log
"""
import time
import numpy as np
import ph1

W = ph1.W
L = 4
rng = np.random.default_rng(7)
Psite = W["build_P_site"](L)
for i in range(2):          # reproduce T2's stream: field 1 is the second draw
    U, th, AT, h = W["random_admissible_U"](rng, L, eps_th=0.035)
    eta = rng.normal(0.0, 1.0, size=(2, L, L))
tU, teta = ph1.theta_U(U), ph1.theta_eta(eta)
print(f"field 1 of T2: h = ({h[0]:+.4f}, {h[1]:+.4f})")
t0 = time.time()
for ns, nk in [(8, 6), (12, 6), (16, 6), (16, 10), (24, 10)]:
    a, pa = W["eval_L_diamond"](L, U, eta, Psite, n_gl_s=ns, n_gl_k=nk)
    b, pb = W["eval_L_diamond"](L, tU, teta, Psite, n_gl_s=ns, n_gl_k=nk)
    print(f"  L-diamond n_gl_s={ns:2d} n_gl_k={nk:2d}: |sum| = {abs(a + b):.2e}   T1 {pa[0]:+.6e}/{pb[0]:+.6e} "
          f"T2 {pa[1]:+.6e}/{pb[1]:+.6e} T3 {pa[2]:+.10e}/{pb[2]:+.10e}  |T1+T2 sum| {abs(pa[0] + pa[1] + pb[0] + pb[1]):.2e} "
          f"|T3 sum| {abs(pa[2] + pb[2]):.2e}  [{time.time() - t0:.0f}s]", flush=True)
for ns, nk in [(8, 6), (16, 10)]:
    a = W["eval_Lbar_diamond"](L, U, eta, Psite, n_gl_s=ns, n_gl_k=nk)
    b = W["eval_Lbar_diamond"](L, tU, teta, Psite, n_gl_s=ns, n_gl_k=nk)
    print(f"  Lbar      n_gl_s={ns:2d} n_gl_k={nk:2d}: Lbar = {a:+.12e}, |sum| = {abs(a + b):.2e}  [{time.time() - t0:.0f}s]",
          flush=True)
print("DONE")
