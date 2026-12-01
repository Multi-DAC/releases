"""Claim 1 of Wren's letter 97, widened: the trace identity
    Tr(dD[thU] Phat_-[thU] D[thU]^-1 P_+) = conj Tr(dD[U] Phat_-[U] D[U]^-1 P_+)
and the curvature flip curv[thU] = -curv[U], at more fields than her one sample: L = 4 and 6, link angles uniform in
(-a, a) with a = 0.2 and 0.8 (the second far outside admissibility, to see whether the identity is algebraic), both kernels
H_W and H_T, 3 fields each, random directions. Her builders (build_DW, build_Dov, ref_A) are copied verbatim from
probe_2d_345_half_a.py (sha256 4fd8c3a8...), since her file runs on import.
Plan (after clock reading 02:47): pass = every |identity residual| / |value| < 1e-9 (finite differences at step 1e-5
are exact for these smooth functions only to ~1e-10). Killer: any residual above 1e-6.
"""
import numpy as np
from scipy.linalg import eigh

G0 = np.array([[0, 1], [1, 0]], dtype=complex)
G1 = np.array([[0, -1j], [1j, 0]], dtype=complex)
G5 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)
Pp = np.array([[1, 0], [0, 0]], dtype=complex)


def build_DW(A0, A1, m, Lt, Ls=None, ap_time=True, ap_space=False):
    if Ls is None:
        Ls = Lt
    V = Lt * Ls
    D = np.zeros((2 * V, 2 * V), dtype=complex)
    for t in range(Lt):
        for x in range(Ls):
            i = t * Ls + x
            D[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] += (2.0 - m) * I2
            u0 = np.exp(1j * A0[t, x]) * (-1.0 if (ap_time and t == Lt - 1) else 1.0)
            j0 = ((t + 1) % Lt) * Ls + x
            D[2 * i : 2 * i + 2, 2 * j0 : 2 * j0 + 2] += -0.5 * (I2 - G0) * u0
            D[2 * j0 : 2 * j0 + 2, 2 * i : 2 * i + 2] += -0.5 * (I2 + G0) * np.conj(u0)
            u1 = np.exp(1j * A1[t, x]) * (-1.0 if (ap_space and x == Ls - 1) else 1.0)
            j1 = t * Ls + (x + 1) % Ls
            D[2 * i : 2 * i + 2, 2 * j1 : 2 * j1 + 2] += -0.5 * (I2 - G1) * u1
            D[2 * j1 : 2 * j1 + 2, 2 * i : 2 * i + 2] += -0.5 * (I2 + G1) * np.conj(u1)
    return D


def build_Dov(A0, A1, m, L, kernel="HT", ap_time=True, ap_space=False):
    V = L * L
    G5_f = np.kron(np.eye(V), G5)
    DW = build_DW(A0, A1, m, L, L, ap_time=ap_time, ap_space=ap_space)
    if kernel == "HW":
        H = G5_f @ DW
    else:
        H = G5_f @ DW @ np.linalg.inv(2.0 * np.eye(2 * V) + DW)
    H = 0.5 * (H + H.conj().T)
    w, v = eigh(H)
    sgnH = (v * np.sign(w)) @ v.conj().T
    Dov = 0.5 * (np.eye(2 * V) + G5_f @ sgnH)
    hPm = 0.5 * (np.eye(2 * V) + sgnH)
    return Dov, hPm, w, v


def ref_A(a0, a1):
    L = a0.shape[0]
    b0, b1 = np.zeros_like(a0), np.zeros_like(a1)
    for t in range(L):
        b1[t, :] = a1[L - 1 - t, :]
        b0[t, :] = -a0[(L - 2 - t) % L, :]
    return b0, b1


rng = np.random.default_rng(271127)
m = 0.7
import sys
h = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-5
worst = 0.0
for L in (4, 6):
    V = L * L
    Pp_f = np.kron(np.eye(V), Pp)
    for a in (0.2, 0.8):
        for kern in ("HW", "HT"):
            res_id, res_cv, mins = [], [], []
            for _ in range(3):
                A0, A1 = rng.uniform(-a, a, (L, L)), rng.uniform(-a, a, (L, L))
                e0, e1 = rng.normal(0, 1, (L, L)), rng.normal(0, 1, (L, L))
                z0, z1 = rng.normal(0, 1, (L, L)), rng.normal(0, 1, (L, L))
                out = {}
                for tag, (B0, B1, E0, E1, Z0_, Z1_) in {
                    "U": (A0, A1, e0, e1, z0, z1),
                    "thU": ref_A(A0, A1) + ref_A(e0, e1) + ref_A(z0, z1),
                }.items():
                    D, hPm, w, _ = build_Dov(B0, B1, m, L, kern)
                    Dp, hPp, _, _ = build_Dov(B0 + h * E0, B1 + h * E1, m, L, kern)
                    Dm, hPmm, _, _ = build_Dov(B0 - h * E0, B1 - h * E1, m, L, kern)
                    _, hZp, _, _ = build_Dov(B0 + h * Z0_, B1 + h * Z1_, m, L, kern)
                    _, hZm, _, _ = build_Dov(B0 - h * Z0_, B1 - h * Z1_, m, L, kern)
                    dD, dPe, dPz = (Dp - Dm) / (2 * h), (hPp - hPmm) / (2 * h), (hZp - hZm) / (2 * h)
                    v1 = np.trace(dD @ hPm @ np.linalg.inv(D) @ Pp_f)
                    cv = 1j * np.trace(hPm @ (dPe @ dPz - dPz @ dPe))
                    out[tag] = (v1, cv, np.abs(w).min())
                r1 = abs(out["thU"][0] - np.conj(out["U"][0])) / abs(out["U"][0])
                r2 = abs(out["thU"][1] + out["U"][1]) / max(abs(out["U"][1]), 1e-300)
                res_id.append(r1)
                res_cv.append(r2)
                mins.append(out["U"][2])
                worst = max(worst, r1, r2)
            print("L=%d a=%.1f %s: max rel residual identity %.1e, curvature flip %.1e; min |eig H| %.3f"
                  % (L, a, kern, max(res_id), max(res_cv), min(mins)))
print("worst %.1e -> %s" % (worst, "PASS" if worst < 1e-9 else ("KILL" if worst > 1e-6 else "UNCLEAR")))
