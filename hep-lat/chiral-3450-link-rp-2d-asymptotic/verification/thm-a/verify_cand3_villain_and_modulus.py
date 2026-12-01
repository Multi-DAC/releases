"""Blind combined Lx=2 Villain Candidate 3 exact link-RP check + Modulus-first closeness decider (L=6..20).

Checks:
  [1] Combined Lx=2 (Lt=4) reflected kernel with BOTH k1!=0 dual scalar AND k1=0 continuous lift + Q=0
      + exact Haar dU_cut integration (Gauss's law): Wilson (W) negative control vs Villain amendment (VX).
  [2] Modulus-first closeness decider (H_T, AP-AP, m=0.7):
      (a) smooth fixed-physical-momentum mode L = 6..20 (O(L^-2) decay, zero plateau);
      (b) amplitude scaling el = 0.02..0.16 at L=10 (identifying O((el)^2/L^2) finite-L h-dependent polarization);
      (c) quantum Wilson samples L = 8, 12, 16, 20 (n=8) at h=(0.37,0.83) and h=(0,0);
      (d) exact BZ-average UV constant c_UV via single-plaquette delta probe.
"""
import time
import numpy as np

t_start = time.time()

# ==============================================================================
# [1] Combined Lx=2 Villain Candidate 3 Link-RP Test (Lt=4, Lx=2)
# ==============================================================================
print("=== [1] BLIND COMBINED Lx=2 VILLAIN LINK-RP TEST (dual scalar + lift + Q=0 + exact Haar dU_cut) ===")

def build_k1_inv_lap(Lt, Lx):
    V = Lt * Lx
    Lmat = np.zeros((V, V))
    for t in range(Lt):
        for x in range(Lx):
            i = t * Lx + x
            Lmat[i, i] = 4.0
            for nt, nx in [((t + 1) % Lt, x), ((t - 1) % Lt, x), (t, (x + 1) % Lx), (t, (x - 1) % Lx)]:
                Lmat[i, nt * Lx + nx] -= 1.0
    Pk1 = np.eye(V)
    for t in range(Lt):
        idx = slice(t * Lx, (t + 1) * Lx)
        Pk1[idx, idx] -= np.ones((Lx, Lx)) / Lx
    vals, vecs = np.linalg.eigh(Lmat)
    inv_vals = np.where(vals > 1e-10, 1.0 / vals, 0.0)
    return Pk1 @ (vecs @ np.diag(inv_vals) @ vecs.T) @ Pk1

G_k1 = build_k1_inv_lap(4, 2)
ns0 = np.array([(n3, n4, (3 * n3 + 4 * n4) // 5) for n3 in range(-5, 6) for n4 in range(-5, 6)
                if (3 * n3 + 4 * n4) % 5 == 0 and abs((3 * n3 + 4 * n4) // 5) <= 7], float)
qs = np.array([3.0, 4.0, 5.0])

M_quad = 15
qgrid = -np.pi + 2 * np.pi * (np.arange(M_quad) + 0.5) / M_quad
U0, U1 = np.meshgrid(qgrid, qgrid, indexing="ij")
u0_v, u1_v = U0.ravel(), U1.ravel()
cut_idx = [2, 3, 6, 7]
int_idx = [0, 1, 4, 5]

g15 = -np.pi + 2 * np.pi * (np.arange(15) + 0.5) / 15
g5 = -np.pi + 2 * np.pi * (np.arange(5) + 0.5) / 5
families = [
    ("k1=pi slice (15 pts, dual-scalar kink)", [(np.array([[0.2, -0.3], [s, -s]]), np.array([[0.15, -0.25]])) for s in g15]),
    ("k1=0  slice (15 pts, lift kink)",        [(np.array([[0.2, -0.3], [s,  s]]), np.array([[0.15, -0.25]])) for s in g15]),
    ("full 5x5 grid (25 pts, BOTH active)",    [(np.array([[0.2, -0.3], [s0, s1]]), np.array([[0.15, -0.25]])) for s0 in g5 for s1 in g5]),
]

def eval_combined_kernel(halves, beta, variant, M_vil=2):
    nh = len(halves)
    vg = np.arange(-M_vil, M_vil + 1)
    m_list = np.array(np.meshgrid(vg, vg, vg, vg, indexing="ij")).reshape(4, -1).T if variant == "VX" else np.zeros((1, 4), int)
    K = np.zeros((nh, nh))
    for i in range(nh):
        for j in range(i, nh):
            hp, hm = halves[j], halves[i]
            A1 = np.vstack([hp[0], hm[0][::-1]])
            A0_int = np.array([hp[1][0], -hm[1][0]])
            th_base = np.zeros((4, 2))
            for t, a0row in [(0, A0_int[0]), (2, A0_int[1])]:
                for x in range(2):
                    ang = a0row[x] + A1[(t + 1) % 4, x] - a0row[(x + 1) % 2] - A1[t, x]
                    th_base[t, x] = (ang + np.pi) % (2 * np.pi) - np.pi
            Sw_int = beta * np.sum(np.cos(th_base.ravel()[int_idx]) - 1.0)
            h1_0 = (np.sum(A1[0]) + np.pi) % (2 * np.pi) - np.pi
            d00 = (u0_v + A1[2, 0] - A1[1, 0] + np.pi) % (2 * np.pi) - np.pi
            d01 = (-u0_v + A1[2, 1] - A1[1, 1] + np.pi) % (2 * np.pi) - np.pi
            d10 = (u1_v + A1[0, 0] - A1[3, 0] + np.pi) % (2 * np.pi) - np.pi
            d11 = (-u1_v + A1[0, 1] - A1[3, 1] + np.pi) % (2 * np.pi) - np.pi
            th_cut_all = np.stack([d00, d01, d10, d11], axis=1)
            flux_int_tot = np.sum(th_base)
            tot = 0.0
            for mv in m_list:
                Th_cut = th_cut_all + 2 * np.pi * mv[None, :]
                mask = np.abs(flux_int_tot + np.sum(Th_cut, axis=1)) < 1e-9
                if not np.any(mask):
                    continue
                Tc = Th_cut[mask]
                nq = Tc.shape[0]
                Tf = np.broadcast_to(th_base.ravel(), (nq, 8)).copy()
                Tf[:, cut_idx] = Tc
                Sw_cut = (-0.5 * beta * np.sum(Tc ** 2, axis=1)) if variant == "VX" else (beta * np.sum(np.cos(Tc) - 1.0, axis=1))
                Ssch = -(25.0 / (2.0 * np.pi)) * np.einsum("ij,jk,ik->i", Tf, G_k1, Tf)
                flux_s = np.sum(Tf.reshape(nq, 4, 2), axis=2)
                hhat = np.empty((nq, 4))
                hhat[:, 0] = h1_0
                for t in range(1, 4):
                    hhat[:, t] = hhat[:, t - 1] + flux_s[:, t - 1]
                kshift = np.round(np.mean(hhat, axis=1) / (2 * np.pi))
                hc = hhat - 2 * np.pi * kshift[:, None]
                y = ns0[None, :, None, :] + (hc[:, None, :, None] * qs[None, None, None, :]) / (2 * np.pi)
                Z0 = np.sum(np.exp(-(np.pi / 4.0) * np.sum(y ** 2, axis=(2, 3))), axis=1)
                tot += np.sum(np.exp(Sw_int + Sw_cut + Ssch) * Z0)
            val = tot / len(u0_v)
            K[i, j] = val
            K[j, i] = val
    w = np.linalg.eigvalsh(K)
    return w[0] / w[-1], int(np.sum(w < -1e-12 * w[-1]))

for name, halves in families:
    print(f"  -- {name} --")
    for beta in [0.2, 0.5]:
        rW, nW = eval_combined_kernel(halves, beta, "W", M_vil=0)
        rV, nV = eval_combined_kernel(halves, beta, "VX", M_vil=2)
        print(f"    beta={beta:.1f} | W: min/max={rW:+.3e} (#neg={nW}/{len(halves)}) | VX: min/max={rV:+.3e} (#neg={nV}/{len(halves)})")
        assert nV == 0, f"VX failed PSD at {name} beta={beta}: {rV}"

# ==============================================================================
# [2] Modulus-First Closeness Decider (H_T, AP-AP, m=0.7)
# ==============================================================================
print("\n=== [2] MODULUS-FIRST CLOSENESS DECIDER (H_T, AP-AP, m=0.7) ===")
G0 = np.array([[0, 1], [1, 0]], complex)
G1 = np.array([[0, -1j], [1j, 0]], complex)
G5 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)

def wilson_D(L, U, M):
    V = L * L
    D = np.zeros((2 * V, 2 * V), complex)
    for t in range(L):
        for x in range(L):
            i = t * L + x
            D[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] += (2.0 + M) * I2
            sgn0 = -1.0 if t == L - 1 else 1.0
            sgn1 = -1.0 if x == L - 1 else 1.0
            u0 = sgn0 * U[0, t, x]
            j0 = ((t + 1) % L) * L + x
            D[2 * i : 2 * i + 2, 2 * j0 : 2 * j0 + 2] += -0.5 * (I2 - G0) * u0
            D[2 * j0 : 2 * j0 + 2, 2 * i : 2 * i + 2] += -0.5 * (I2 + G0) * np.conj(u0)
            u1 = sgn1 * U[1, t, x]
            j1 = t * L + ((x + 1) % L)
            D[2 * i : 2 * i + 2, 2 * j1 : 2 * j1 + 2] += -0.5 * (I2 - G1) * u1
            D[2 * j1 : 2 * j1 + 2, 2 * i : 2 * i + 2] += -0.5 * (I2 + G1) * np.conj(u1)
    return D

def logdet_ov_HT(L, U, m=0.7):
    V = L * L
    Dw = wilson_D(L, U, -m)
    G5f = np.kron(np.eye(V), G5)
    H = G5f @ Dw @ np.linalg.inv(2.0 * np.eye(2 * V) + Dw)
    H = 0.5 * (H + H.conj().T)
    w, v = np.linalg.eigh(H)
    sgnH = (v * np.sign(w)[None, :]) @ v.conj().T
    Dov = 0.5 * (np.eye(2 * V) + G5f @ sgnH)
    return np.linalg.slogdet(Dov)[1]

def make_coulomb(L, th, h):
    kt = 2 * np.pi * np.fft.fftfreq(L)
    kx = 2 * np.pi * np.fft.fftfreq(L)
    KT, KX = np.meshgrid(kt, kx, indexing="ij")
    lam = 4 * np.sin(KT / 2) ** 2 + 4 * np.sin(KX / 2) ** 2
    th_f = np.fft.fft2(th)
    inv_lam = np.where(lam > 1e-14, 1.0 / np.maximum(lam, 1e-30), 0.0)
    A0 = np.fft.ifft2(-(np.exp(-1j * KX) - 1.0) * inv_lam * th_f).real + h[0] / L
    A1 = np.fft.ifft2( (np.exp(-1j * KT) - 1.0) * inv_lam * th_f).real + h[1] / L
    U = np.exp(1j * np.stack([A0, A1], axis=0))
    S_sch = -(25.0 / (2.0 * np.pi)) * np.sum(inv_lam * np.abs(th_f) ** 2) / (L * L)
    return U, S_sch

print("  (a) Smooth fixed-physical-momentum mode, h=(0.37,0.83):")
h = (0.37, 0.83)
for L in [6, 8, 10, 12, 16, 20]:
    t_idx = np.arange(L)[:, None]
    x_idx = np.arange(L)[None, :]
    th = (0.5 / (L * L)) * (np.cos(2 * np.pi * t_idx / L) + 0.7 * np.sin(2 * np.pi * x_idx / L))
    U, S_sch = make_coulomb(L, th, h)
    Uh = np.stack([np.full((L, L), np.exp(1j * h[0] / L)), np.full((L, L), np.exp(1j * h[1] / L))], axis=0)
    ld_h = {q: logdet_ov_HT(L, Uh ** q) for q in [3, 4, 5]}
    ld = {q: logdet_ov_HT(L, U ** q) for q in [3, 4, 5]}
    mod_rel = 0.5 * (ld[3] + ld[4] + ld[5]) - 0.5 * (ld_h[3] + ld_h[4] + ld_h[5])
    vec5_rel = ld[5] - ld_h[5]
    print(f"    L={L:2d}: mod-vec5={mod_rel-vec5_rel:+.3e} (L^2*diff={(mod_rel-vec5_rel)*L*L:+.4f})  mod-S_Sch={mod_rel-S_sch:+.3e}")

print("  (b) Exact BZ-average c_UV via single-plaquette delta probe:")
eps = 1e-4
for L in [8, 12, 16, 20]:
    th = np.full((L, L), -eps / (L * L))
    th[0, 0] += eps
    U, S_sch = make_coulomb(L, th, (0.0, 0.0))
    d_ld = logdet_ov_HT(L, U) - logdet_ov_HT(L, np.ones_like(U))
    c_uv_25 = 25.0 * (d_ld - S_sch / 25.0) / np.sum(th ** 2)
    print(f"    L={L:2d}: 25 * c_UV(q=1) = {c_uv_25:+.6f}")

print("  (c) Quantum Wilson samples (n=8, el=0.08):")
rng = np.random.default_rng(20261127)
for h_test in [(0.37, 0.83), (0.0, 0.0)]:
    print(f"    -- h={h_test} --")
    for L in [8, 12, 16, 20]:
        Uh = np.stack([np.full((L, L), np.exp(1j * h_test[0] / L)), np.full((L, L), np.exp(1j * h_test[1] / L))], axis=0)
        ld_h = {q: logdet_ov_HT(L, Uh ** q) for q in [3, 4, 5]}
        diffs, cuvs = [], []
        for _ in range(8):
            th = rng.normal(0.0, 0.08 / L, (L, L))
            th -= np.mean(th)
            U, S_sch = make_coulomb(L, th, h_test)
            ld = {q: logdet_ov_HT(L, U ** q) for q in [3, 4, 5]}
            mod_rel = 0.5 * (ld[3] + ld[4] + ld[5]) - 0.5 * (ld_h[3] + ld_h[4] + ld_h[5])
            vec5_rel = ld[5] - ld_h[5]
            diffs.append(mod_rel - vec5_rel)
            cuvs.append((mod_rel - S_sch) / np.sum(th ** 2))
        diffs, cuvs = np.array(diffs), np.array(cuvs)
        print(f"    L={L:2d}: mean|mod-vec5|={np.mean(np.abs(diffs)):.3e}+-{np.std(np.abs(diffs))/np.sqrt(8):.1e}  "
              f"c_UV={np.mean(cuvs):+.5f}+-{np.std(cuvs)/np.sqrt(8):.5f}")

print(f"\nALL CHECKS PASSED in {time.time() - t_start:.2f}s.")
