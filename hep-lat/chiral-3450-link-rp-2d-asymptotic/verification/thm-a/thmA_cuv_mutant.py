"""Mutant for thmA_cuv.py: the c_UV factor on the crossing plaquettes X uses the PRINCIPAL angle instead of the
Villain angle Theta = theta + 2 pi m. Off X it is unchanged. Written before the run: if the reading "only step 4
sees the X weight, and it needs e^{-(beta - 2c) Theta^2 / 2}" is right, this mutant may go negative while
thmA_cuv.py stays PSD. A PSD result here would mean the test cannot see the difference at these sizes (information).
Run: python -I -B thmA_cuv_mutant.py  (from wren103/)"""
import numpy as np
src = open("verify_cand3_villain_and_modulus.py").read()  # release copy: was in101/verify_cand3_villain_and_modulus.py
body = src[:src.index("for name, halves in families:")]
old = "np.exp(Sw_int + Sw_cut + Ssch)"
assert body.count(old) == 1
body = body.replace(old, "np.exp(Sw_int + Sw_cut + Ssch + CUV * (np.sum(th_base.ravel()[int_idx] ** 2)"
                         " + np.sum(th_cut_all[mask] ** 2, axis=1)))")
g = {}
exec(body, g)
g["CUV"] = 0.776
for name, halves in g["families"]:
    for beta in (1.7, 2.0, 3.0):
        rV, nV = g["eval_combined_kernel"](halves, beta, "VX", M_vil=3)
        print("MUTANT CUV=0.776 beta=%.1f %-40s VX(principal c-term on X): min/max %+.3e #neg %d"
              % (beta, name[:40], rV, nV), flush=True)
