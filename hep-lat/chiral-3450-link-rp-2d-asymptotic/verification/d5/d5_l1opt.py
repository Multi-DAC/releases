"""L1-optimal real lambda for the Fock-form ratio r_L(h1) = |Zbar|/Zflat saved by fock2.py c (rL_<L>.npy).
D5' (Lemma S normalisation) = min_m sum |r - m| zf / (m sum zf); D5 (305 normalisation) = min_m sum |r - m| zf / sum r zf."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fock2 as f2
for L in (8, 12, 16, 24, 32, 64, 128):
    hg, dev = np.load(f"rL_{L}.npy")
    zf = f2.zflat(hg)
    r = 1 + dev
    o = np.argsort(r); cw = np.cumsum(zf[o]) / zf.sum()
    m = r[o][np.searchsorted(cw, 0.5)]
    ms = np.linspace(m * (1 - 1e-3), m * (1 + 1e-3), 2001)
    d5p = min(np.sum(np.abs(r - x) * zf) / (x * zf.sum()) for x in ms)
    d5 = min(np.sum(np.abs(r - x) * zf) / np.sum(r * zf) for x in ms)
    print(f"L={L:<4} D5' {d5p:.4e} (L^2 x {d5p*L*L:.4f})   D5 (305 normalisation) {d5:.4e} (L^2 x {d5*L*L:.4f})")
