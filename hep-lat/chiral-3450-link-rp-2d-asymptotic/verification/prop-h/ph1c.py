"""Prop H Day 1, T2c: T2b showed the theta-oddness residual (1.2e-8, all in Term 1 + Term 2) is flat in both quadrature
orders. The one remaining numerical knob is the central finite-difference step eps_fd = 2e-5 inside Wren's
eval_L_diamond (delta_eta k[V_s] in Term 2). Re-exec that function with eps_fd as a parameter: an FD error scales as
eps^2 (and as 1/eps at rounding); a real defect stays put.
Run: OPENBLAS_NUM_THREADS=1 python -B ph1c.py > out-ph1c.log
"""
import time
import numpy as np
import ph1

W = ph1.W
fsrc = ph1.src[ph1.src.index("def eval_L_diamond("):ph1.src.index("def eval_Lbar_diamond(")]
assert fsrc.count("eps_fd = 2e-5") == 1
exec(compile(fsrc.replace("eps_fd = 2e-5", "eps_fd = EPS_FD"), "eval_L_diamond_eps", "exec"), W)

L = 4
rng = np.random.default_rng(7)
Psite = W["build_P_site"](L)
for i in range(2):
    U, th, AT, h = W["random_admissible_U"](rng, L, eps_th=0.035)
    eta = rng.normal(0.0, 1.0, size=(2, L, L))
tU, teta = ph1.theta_U(U), ph1.theta_eta(eta)
t0 = time.time()
print(f"field 1 of T2: h = ({h[0]:+.4f}, {h[1]:+.4f}); unaveraged L-diamond, n_gl_s = 8, n_gl_k = 6")
for eps in [8e-5, 4e-5, 2e-5, 1e-5, 5e-6]:
    W["EPS_FD"] = eps
    a, pa = W["eval_L_diamond"](L, U, eta, Psite)
    b, pb = W["eval_L_diamond"](L, tU, teta, Psite)
    print(f"  eps_fd = {eps:.0e}: L = {a:+.12e}  |L[U] + L[thU]| = {abs(a + b):.3e}   T2 = {pa[1]:+.12e} / {pb[1]:+.12e}"
          f"  [{time.time() - t0:.0f}s]", flush=True)
print("DONE")
