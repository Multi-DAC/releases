"""Control for THM-A-C-PROOF.md section 3: the interior plaquette weight W only needs to be real and EVEN.

Wren's eval_combined_kernel (a37c2377, letter 101) exec'd verbatim with four textual patches (asserted unique):
  (1) the interior exponent gains + sum log WFUN(theta_int) (WFUN multiplies the Wilson weight on the 4 interior plaquettes);
  (2), (3) the kernel is filled for ALL (i, j), not mirrored from j >= i;
  (4) eigenvalues are taken of the symmetric part, and the full K is kept, so its asymmetry can be read.
RP over complex test functions <=> K Hermitian (here real: symmetric) AND PSD. So the statistic is the pair
  asym := max|K - K^T| / max|K|  and  min/max eigenvalue of (K + K^T)/2.

Prediction (written before the run), VX variant, M_vil = 3, beta = 0.5 and 2.0, all three families:
  - WFUN = 1:                       asym <= 1e-12 and #neg = 0; at beta = 0.5, min/max agrees to round-off
                                    (both > -1e-12) with the VX rows of run/out-thmA-cuv.log, CUV = 0, M_vil = 3.
  - WFUN = 1 + 0.5 cos(2 theta) (even, not Wilson):  asym <= 1e-12 and #neg = 0.
  - WFUN = 1 + 0.5 sin(theta)   (real, positive, NOT even): asym >= 1e-3 in every family, so RP fails
                                    (some complex F gives a non-real value), whatever the sign of the symmetric part.
Run from wren103/: python -I -B thmA_W_parity.py
"""
import numpy as np

src = open("verify_cand3_villain_and_modulus.py").read()  # release copy: was in101/verify_cand3_villain_and_modulus.py
body = src[:src.index("for name, halves in families:")]
patches = [
    ("Sw_int = beta * np.sum(np.cos(th_base.ravel()[int_idx]) - 1.0)",
     "Sw_int = beta * np.sum(np.cos(th_base.ravel()[int_idx]) - 1.0) + np.sum(np.log(WFUN(th_base.ravel()[int_idx])))"),
    ("for j in range(i, nh):", "for j in range(nh):"),
    ("            K[j, i] = val\n", ""),
    ("w = np.linalg.eigvalsh(K)", "KLAST[0] = K.copy(); w = np.linalg.eigvalsh(0.5 * (K + K.T))"),
]
for old, new in patches:
    assert body.count(old) == 1, old
    body = body.replace(old, new)
g = {"KLAST": [None]}
exec(body, g)

WFUNS = (
    ("W=1", lambda th: np.ones_like(th)),
    ("W=1+0.5cos2th (even)", lambda th: 1.0 + 0.5 * np.cos(2 * th)),
    ("W=1+0.5sin th (odd part)", lambda th: 1.0 + 0.5 * np.sin(th)),
)
for wname, wf in WFUNS:
    g["WFUN"] = wf
    for name, halves in g["families"]:
        for beta in (0.5, 2.0):
            r, n = g["eval_combined_kernel"](halves, beta, "VX", M_vil=3)
            K = g["KLAST"][0]
            asym = np.abs(K - K.T).max() / np.abs(K).max()
            print("%-26s beta=%.1f %-40s VX: min/max %+.3e #neg %d | asym %.2e"
                  % (wname, beta, name[:40], r, n, asym), flush=True)
