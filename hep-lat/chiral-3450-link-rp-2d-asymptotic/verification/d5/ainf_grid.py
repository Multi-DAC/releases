"""A_inf on finer holonomy grids: the L1-optimal-lambda A_inf of d5/fock3.py, with the grid size Nf as an argument.

Usage (from this folder): python -B ainf_grid.py <d5 folder> L Nf [Nf ...] [nh0=N] [eps=E]
fock3.py fixes Nf = 256 (its line 60) and prints A_inf to 4 digits. This script imports fock3's own functions
(fock3.parts, fock2.zflat) unchanged and repeats its A_inf lines for each Nf, printing 6 digits. Control: Nf = 256
must give fock3's printed 1.1718 (L1-optimal) and 1.1728 (weighted mean). It writes nothing.
nh0= and eps= (added after the first logs, which use fock3.parts' defaults nh0 = 1024, eps = 1e-5) pass the h_0 grid
size and the finite-difference step to fock3.parts, to test that the value does not depend on them either.
"""
import os
import sys

import numpy as np

D5 = os.path.abspath(sys.argv[1])
sys.path.insert(0, D5)
os.chdir(D5)  # fock3/fock2 may read files beside themselves
import fock3  # noqa: E402
f2 = fock3.f2

L = int(sys.argv[2])
opts = dict(a.split("=", 1) for a in sys.argv[3:] if "=" in a)
kw = {}
if "nh0" in opts:
    kw["nh0"] = int(opts["nh0"])
if "eps" in opts:
    kw["eps"] = float(opts["eps"])
for Nf in [int(a) for a in sys.argv[3:] if "=" not in a]:
    hg = (np.arange(Nf) + 0.5) * 2 * np.pi / Nf
    zf = f2.zflat(hg)
    P = [fock3.parts(L, h, **kw) for h in hg]
    b4 = np.array([p["b4"] for p in P])
    r3 = np.array([p["r3"] for p in P])
    rho2 = 2 * np.pi ** 3 / 3 * (b4 + 4 * r3)
    lam = np.sum(rho2 * zf) / np.sum(zf)
    A_mean = np.sum(np.abs(rho2 - lam) * zf) / np.sum(zf)
    o = np.argsort(rho2)
    cw = np.cumsum(zf[o]) / np.sum(zf)
    med = rho2[o][np.searchsorted(cw, 0.5)]
    A_med = np.sum(np.abs(rho2 - med) * zf) / np.sum(zf)
    tag = "".join(" %s=%s" % (k, v) for k, v in sorted(kw.items()))
    print(f"L={L} Nf={Nf:<5} A_inf (L1-optimal lambda) {A_med:.6f}; (weighted-mean lambda) {A_mean:.6f}; "
          f"sup|rho_2 - mean| {np.max(np.abs(rho2 - lam)):.3f}{tag}", flush=True)
