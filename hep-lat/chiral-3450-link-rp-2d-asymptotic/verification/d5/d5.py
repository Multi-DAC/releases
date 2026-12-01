"""D5: flat-holonomy ratio r(h_1) = Zbar_3450[U_h] / w_aux[U_h]. Rule: RULE.md (sha256 d050c2a4..., sealed 11:05:55).
Usage: python -B d5.py <L> <N> [mutant]   (N grid points per holonomy direction; mutant in {none, Z3, anom})
Mode-by-mode overlap Weyl factors on flat AP-AP fields, measure by parallel transport (KK Wilson-line term set to 0).
"""
import sys
import numpy as np
from scipy.optimize import minimize

M = 0.7
S1 = np.array([[0, 1], [1, 0]], dtype=complex)
S2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
S3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)
G0, G1, G5 = S1, S2, S3


def eps_modes(q, h0, h1, L):
    """sgn(H_T) for every mode; h0, h1 arrays of the same shape (...); returns (..., L, L, 2, 2)."""
    h0 = np.asarray(h0, float)[..., None, None]
    h1 = np.asarray(h1, float)[..., None, None]
    n = np.arange(L)
    k0 = (2 * np.pi * n[:, None] + np.pi + q * h0) / L
    k1 = (2 * np.pi * n[None, :] + np.pi + q * h1) / L
    b = (1 - np.cos(k0)) + (1 - np.cos(k1)) - M
    s0, s1 = np.sin(k0), np.sin(k1)
    DW = b[..., None, None] * I2 + 1j * (s0[..., None, None] * G0 + s1[..., None, None] * G1)
    H = G5 @ DW @ np.linalg.inv(2 * I2 + DW)
    H = 0.5 * (H + np.conj(np.swapaxes(H, -1, -2)))
    tr = H[..., 0, 0] + H[..., 1, 1]
    assert np.max(np.abs(tr)) < 1e-12, "H_T not traceless"
    det = H[..., 0, 0] * H[..., 1, 1] - H[..., 0, 1] * H[..., 1, 0]
    return H / np.sqrt(-det.real)[..., None, None]


def proj(eps, chir):
    return 0.5 * (I2 + chir * eps)      # chir = +1: Phat_- (left);  chir = -1: Phat_+ (right)


def start_vec(P, chir):
    e = np.zeros(P.shape[:-1], dtype=complex)
    e[..., 0 if chir == 1 else 1] = 1.0
    u = np.einsum("...ij,...j->...i", P, e)
    return u / np.linalg.norm(u, axis=-1, keepdims=True)


def transport(u, P):
    v = np.einsum("...ij,...j->...i", P, u)
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def log_factor(u, chir):
    """sum over modes of log(mode factor): left (u)_1, right (u)_2. Returns complex log (unwrapped per mode)."""
    f = u[..., 0] if chir == 1 else u[..., 1]
    return np.sum(np.log(f), axis=(-2, -1))


SPECIES = {"none": [(3, 1), (4, 1), (5, -1)], "Z3": [(3, 1), (4, 1), (5, -1)], "anom": [(3, 1), (4, 1), (4, -1)]}


def w_flat(h1, mutant):
    x = np.asarray(h1) / (2 * np.pi)
    if mutant == "Z3":
        out = np.ones_like(x)
        for qq in (3, 4, 5):
            n = np.arange(-8, 9)
            out = out * np.sum(np.exp(-np.pi * (n[None, :] + qq * x[:, None]) ** 2), axis=1)
        return out
    qv = np.array([3, 4, 5] if mutant == "none" else [3, 4, 4], float)
    # Lambda_0 = {n in Z^3 : q_L.n_L - q_R.n_R = 0}: enumerate a box and filter (no basis assumption)
    r = np.arange(-12, 13)
    N3 = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
    sgn = np.array([1, 1, -1])
    lam = N3[(N3 @ (qv * sgn)) == 0]
    d2 = np.sum((lam[None, :, :] + qv[None, None, :] * x[:, None, None]) ** 2, axis=2)
    return np.sum(np.exp(-np.pi * d2), axis=1)


def run(L, N, mutant="none"):
    species = SPECIES[mutant]
    hgrid = (np.arange(N) + 0.5) * 2 * np.pi / N
    logZ = np.zeros((N, N), dtype=complex)          # [i0, i1]
    close0 = np.zeros(N, dtype=complex)            # log Z(h0 + 2pi) - log Z(h0) at each h1
    close1 = 0j
    for q, chir in species:
        # transport along h1 at h0 = hgrid[0]
        P = proj(eps_modes(q, hgrid[0], hgrid[0], L), chir)
        u = start_vec(P, chir)
        col = np.zeros((N, L, L, 2), dtype=complex)
        col[0] = u
        for j in range(1, N):
            u = transport(u, proj(eps_modes(q, hgrid[0], hgrid[j], L), chir))
            col[j] = u
        u_end = transport(u, proj(eps_modes(q, hgrid[0], hgrid[0] + 2 * np.pi, L), chir))
        close1 += log_factor(u_end, chir) - log_factor(col[0], chir)
        # transport along h0 for all h1 at once
        U = col.copy()
        logZ[0] += log_factor(U, chir)
        for i in range(1, N):
            U = transport(U, proj(eps_modes(q, np.full(N, hgrid[i]), hgrid, L), chir))
            logZ[i] += log_factor(U, chir)
        U = transport(U, proj(eps_modes(q, np.full(N, hgrid[0] + 2 * np.pi), hgrid, L), chir))
        close0 += log_factor(U, chir) - log_factor(col, chir)
    ref = np.max(logZ.real)
    Z = np.exp(logZ - ref)
    Zbar = Z.mean(axis=0)
    w = w_flat(hgrid, mutant)
    F0 = np.max(np.abs(np.exp(close0) - 1))
    F1 = abs(np.exp(close1) - 1)
    c2 = np.sum(w * Zbar) / np.sum(w * w)

    def l1(cc):
        c = cc[0] + 1j * cc[1]
        return np.mean(np.abs(Zbar - c * w)) / abs(np.mean(Zbar))

    res = minimize(l1, [c2.real, c2.imag], method="Nelder-Mead", options={"xatol": 1e-14, "fatol": 1e-16, "maxiter": 4000})
    cb = res.x[0] + 1j * res.x[1]
    S = np.max(np.abs(Zbar / (cb * w) - 1))
    return dict(L=L, N=N, mutant=mutant, D5=res.fun, D5_L2=l1([c2.real, c2.imag]), S=S, F0=F0, F1=F1,
                argZbar=np.ptp(np.angle(Zbar / np.mean(Zbar))), Zbar=Zbar, w=w, h=hgrid, c=cb)


if __name__ == "__main__":
    L, N = int(sys.argv[1]), int(sys.argv[2])
    mutant = sys.argv[3] if len(sys.argv) > 3 else "none"
    r = run(L, N, mutant)
    print("L=%2d N=%4d %-4s  D5 %.4e  (L2-c %.4e)  S %.3e  closure F0 %.2e F1 %.2e  spread arg(Zbar) %.2e  |c| %.4e"
          % (L, N, mutant, r["D5"], r["D5_L2"], r["S"], r["F0"], r["F1"], r["argZbar"], abs(r["c"])))
    rr = np.abs(r["Zbar"] / (r["c"] * r["w"]))
    idx = np.linspace(0, N - 1, 9).astype(int)
    print("   h1/2pi: " + " ".join("%.3f" % (r["h"][i] / (2 * np.pi)) for i in idx))
    print("   |r/c|:  " + " ".join("%.5f" % rr[i] for i in idx))
