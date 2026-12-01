"""Lemma W in 2D, check T8: Wbar - W_KK is built from the off-axis coefficients c_{Ll}, l0 l1 != 0, only.
Prints sup|Wbar_mu - W_KK_mu| against B_off := 12 * sum_{l0, l1 != 0} 2 |c_{Ll}| (min(|l0|,|l1|))^-1 and against the
largest axis coefficient |c_(0,L)|; and the h0-oscillation of phi_0 := int (Wbar_0 - W_0) dh0 at fixed h1.
Run: OPENBLAS_NUM_THREADS=1 python -B lw4.py > out-lw4.log
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lw1  # noqa: E402

ng = 128
hg = 2 * np.pi * np.arange(ng) / ng + 1e-3
H0, H1 = np.meshgrid(hg, hg, indexing="ij")
for L in (8, 12, 16, 24, 32):
    A0, A1 = lw1.W_KK(L, H0, H1)
    B0, B1 = lw1.Wbar(L, H0, H1)
    Boff = 12 * sum(2 * abs(lw1.cm(L * a, L * b)) / min(abs(a), abs(b))
                    for a in range(-4, 5) for b in range(-4, 5) if a != 0 and b != 0)
    phi = np.cumsum(B0 - A0, axis=0) * (2 * np.pi / ng)
    print(f"T8 L={L:2d}: sup|Wbar_0 - W_0| = {np.max(np.abs(B0 - A0)):.3e}  sup|Wbar_1 - W_1| = {np.max(np.abs(B1 - A1)):.3e}"
          f"  B_off = {Boff:.3e}  |c_(L,L)| = {abs(lw1.cm(L, L)):.3e}  |c_(0,L)| = {abs(lw1.cm(0, L)):.3e}"
          f"  sup_h1 osc_h0 phi_0 = {np.max(np.ptp(phi, axis=0)):.3e}")
