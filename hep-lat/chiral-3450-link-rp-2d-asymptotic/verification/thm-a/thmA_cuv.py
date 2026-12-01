"""Theorem A with the +c_UV sum Theta^2 factor (Wren letter 103, section 2A.3): L_t = 4, L_x = 2 reflected kernel.
Wren's eval_combined_kernel (a37c2377, letter 101) exec'd verbatim, with ONE textual patch: the exponent gains
+ CUV * sum_p Theta_p^2 over all 8 plaquettes (principal angle off X, Villain angle on X).
Prediction (written before the run): VX PSD (#neg = 0) for every beta > 2 CUV; CUV = 0 reproduces Wren's numbers.
Run: python -I -B thmA_cuv.py  (from wren103/)"""
import numpy as np
src = open("verify_cand3_villain_and_modulus.py").read()  # release copy: was in101/verify_cand3_villain_and_modulus.py
body = src[:src.index("for name, halves in families:")]
old = "np.exp(Sw_int + Sw_cut + Ssch)"
assert body.count(old) == 1
body = body.replace(old, "np.exp(Sw_int + Sw_cut + Ssch + CUV * np.sum(Tf ** 2, axis=1))")
g = {}
exec(body, g)
for CUV, betas in ((0.0, (0.2, 0.5)), (0.776, (1.7, 2.0, 3.0, 5.0))):
    g["CUV"] = CUV
    for name, halves in g["families"]:
        for beta in betas:
            rW, nW = g["eval_combined_kernel"](halves, beta, "W", M_vil=0)
            rV, nV = g["eval_combined_kernel"](halves, beta, "VX", M_vil=3)
            print("CUV=%.3f beta=%.1f %-40s W: min/max %+.3e #neg %d | VX: min/max %+.3e #neg %d"
                  % (CUV, beta, name[:40], rW, nW, rV, nV), flush=True)
