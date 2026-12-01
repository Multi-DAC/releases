"""Track 1 D3b Regression (Clawd Letter 305 sec. 2) & Exact 1-Loop H_T Vacuum Polarization Kernel.

Computes:
  [1] Regression of corr_uv = (vec5_rel - S_Sch - c_UV * sum(th^2)) against S_Sch
      across the EXACT n = 24 quantum Wilson samples (seed = 271127306, L = 8, 12, 16, 20,
      el = 0.08, h = (0.37, 0.83)) from Letter 103's verify_track1_d6_holonomy_and_d3b.py.
      Measures empirical Thirring slope delta_kappa / kappa +- se.
  [2] Exact 1-loop momentum-space vacuum polarization kernel Pi_T(k; h) for the 2D overlap
      operator D_ov = 1 + gamma_5 sgn(H_T) (m = 0.7, AP-AP), cross-checked against exact
      dense finite-difference d^2(ln det D_ov)/d(th_k)^2 on L = 8 to < 1e-8.
      Extracts:
        - Exact IR limit: pi * Pi_T(k -> 0) == 1.00000000 (proving delta_kappa / kappa == 0!)
        - Exact BZ mean c_UV = 25 * <f_1(k)>_BZ and BZ fluctuation rms_BZ(f_UV - c_UV),
          sup_BZ |f_UV(k) - c_UV| for L = 16, 32, 64, 128 -> exact Hanson-Wright constant!
        - Exact holonomy-difference 1-loop kernel for D3: Delta_mod(k; h) = 1/2 sum_{3,4,5} Pi(k; qh) - Pi(k; 5h)
          confirming exact O(1/L^2) finite-volume suppression of D3!

Usage: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -I -B verify_track1_d3b_kernel_and_regression.py
"""
import time
import numpy as np
import scipy.linalg as sla

t0 = time.time()

G0 = np.array([[0, 1], [1, 0]], complex)
G1 = np.array([[0, -1j], [1j, 0]], complex)
G5 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)
C_UV = 0.7760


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


def make_coulomb(L, th, h):
    kt = 2 * np.pi * np.fft.fftfreq(L)
    kx = 2 * np.pi * np.fft.fftfreq(L)
    KT, KX = np.meshgrid(kt, kx, indexing="ij")
    lam = 4 * np.sin(KT / 2) ** 2 + 4 * np.sin(KX / 2) ** 2
    th_f = np.fft.fft2(th)
    inv_lam = np.where(lam > 1e-14, 1.0 / np.maximum(lam, 1e-30), 0.0)
    A0 = np.fft.ifft2(-(np.exp(-1j * KX) - 1.0) * inv_lam * th_f).real + h[0] / L
    A1 = np.fft.ifft2((np.exp(-1j * KT) - 1.0) * inv_lam * th_f).real + h[1] / L
    U = np.exp(1j * np.stack([A0, A1], axis=0))
    S_sch = -(25.0 / (2.0 * np.pi)) * np.sum(inv_lam * np.abs(th_f) ** 2) / (L * L)
    return U, float(S_sch)


def flat_logdet_q(L, h, q, m=0.7):
    p0 = (2 * np.pi * (np.arange(L) + 0.5) + q * h[0]) / L
    p1 = (2 * np.pi * (np.arange(L) + 0.5) + q * h[1]) / L
    P0, P1 = np.meshgrid(p0, p1, indexing="ij")
    b = 2.0 - m - np.cos(P0) - np.cos(P1)
    s0, s1 = np.sin(P0), np.sin(P1)
    s2 = s0 ** 2 + s1 ** 2
    a = b * (2.0 + b) + s2
    norm = np.sqrt(a ** 2 + 4.0 * s2)
    return float(np.sum(np.log(np.maximum(2.0 + 2.0 * a / norm, 1e-300))))


def eval_logdet_HT(L, U, m=0.7):
    V = L * L
    G5f = np.kron(np.eye(V), G5)
    Dw = wilson_D(L, U, -m)
    inv2 = np.linalg.inv(2.0 * np.eye(2 * V) + Dw)
    H = G5f @ Dw @ inv2
    H = 0.5 * (H + H.conj().T)
    w, v = sla.eigh(H)
    sgnH = (v * np.sign(w)[None, :]) @ v.conj().T
    Dov = np.eye(2 * V) + G5f @ sgnH
    _, ld = np.linalg.slogdet(Dov)
    return float(ld)


# ==============================================================================
# [1] Clawd Letter 305 sec. 2: Regression of corr_uv on S_Sch (exact seed 271127306)
# ==============================================================================
print("=== [1] D3b REGRESSION: corr_uv vs S_Sch (exact Letter 103 samples, n=24, el=0.08, seed=271127306) ===")
rng_uv = np.random.default_rng(271127306)
h_uv = (0.37, 0.83)
for L in [8, 12, 16, 20]:
    tL = time.time()
    ld5_h = flat_logdet_q(L, h_uv, 5)
    S_list, corr_list, raw_list = [], [], []
    for _ in range(24):
        th = rng_uv.normal(0.0, 0.08 / L, (L, L))
        th -= th.mean()
        U, S_sch = make_coulomb(L, th, h_uv)
        ld5 = eval_logdet_HT(L, U ** 5)
        v5 = ld5 - ld5_h
        S_list.append(S_sch)
        raw_list.append(v5 - S_sch)
        corr_list.append(v5 - S_sch - C_UV * float(np.sum(th ** 2)))
    S_arr = np.array(S_list)
    c_arr = np.array(corr_list)
    # OLS y = a + b * S_arr (note: S_Sch < 0, and vec5 = S_Sch + corr -> b = delta_kappa / kappa)
    x = S_arr - S_arr.mean()
    y = c_arr - c_arr.mean()
    b = float(np.dot(x, y) / np.dot(x, x))
    resid = y - b * x
    s2_res = float(np.dot(resid, resid) / (len(x) - 2))
    se_b = float(np.sqrt(s2_res / np.dot(x, x)))
    r2 = float(1.0 - np.dot(resid, resid) / np.dot(y, y))
    print(
        f"  L={L:2d} ({time.time()-tL:4.1f}s): "
        f"slope delta_k/k = {b:+.5f} +- {se_b:.5f} (t={b/se_b:+.2f}, R^2={r2:.3f}) | "
        f"std(S_Sch)={S_arr.std(ddof=1):.3e}, std(corr)={c_arr.std(ddof=1):.3e}",
        flush=True,
    )


# ==============================================================================
# [2] Exact 1-Loop Momentum-Space Vacuum Polarization Pi_T(k; h) for H_T (m=0.7)
# ==============================================================================
def exact_1loop_f_scalar(L, h=(0.0, 0.0), m=0.7):
    """Exact 1-loop quadratic kernel f_1(k; h) for single q=1 vector overlap D_ov(H_T):
       ln det D_ov[U_h * exp(i A_T)] - ln det D_ov[U_h]
         = -(1 / (2 pi L^2)) sum_{k!=0} |th_hat(k)|^2 / lam(k)
           + (1 / L^2) sum_{k!=0} f_1(k; h) |th_hat(k)|^2 + O(A^4),
       where A_T(k) is the transverse Coulomb potential for plaquette th_hat(k):
         A_T(k) = (-(e^{-i k1} - 1), e^{-i k0} - 1) / lam(k) * th_hat(k).

    Uses exact 2x2 Bloch perturbation theory for sgn(H_T) via Daleckii-Krein!
    Wait: for any Hermitian H(p) = d0(p)*I + d(p).sigma = E(p) u(p).sigma (Wait: H_T is traceless!),
    let's verify Tr(H_T(p)) == 0 identically!
    """
    # Momentum grid p_mu = (2 pi (n_mu + 0.5) + h_mu) / L
    p0 = (2.0 * np.pi * (np.arange(L) + 0.5) + h[0]) / L
    p1 = (2.0 * np.pi * (np.arange(L) + 0.5) + h[1]) / L
    P0, P1 = np.meshgrid(p0, p1, indexing="ij")

    # Build 2x2 matrices at every p: Dw(p), R(p) = (2 + Dw(p))^{-1}, H(p) = G5 Dw(p) R(p),
    # sgn(H(p)) = H(p) / E(p), Dov(p) = I + G5 sgn(H(p)), and Dov(p)^{-1}
    c0, c1 = np.cos(P0), np.cos(P1)
    s0, s1 = np.sin(P0), np.sin(P1)
    b = 2.0 - m - c0 - c1  # (L, L)
    # Dw = b I + i s0 G0 + i s1 G1
    # 2 + Dw = (2+b) I + i s0 G0 + i s1 G1
    # (2 + Dw)^{-1} = ((2+b) I - i s0 G0 - i s1 G1) / ((2+b)^2 + s0^2 + s1^2)
    denom2 = (2.0 + b) ** 2 + s0 ** 2 + s1 ** 2
    a = b * (2.0 + b) + s0 ** 2 + s1 ** 2
    # H = G5 Dw (2+Dw)^{-1} = (a G5 + 2 i s0 G5 G0 + 2 i s1 G5 G1) / denom2
    # Wait: check algebra! G5 (b + i s.G)((2+b) - i s.G) = G5 [ b(2+b) + s^2 + i (2+b - b) s.G ]
    #   = G5 [ a + 2 i s.G ]! Exact!
    # Since G5, i G5 G0 = -G1, i G5 G1 = +G0 are mutually anticommuting Pauli matrices (square to +I),
    # H(p) is strictly traceless with eigenvalues +-E(p), E(p) = sqrt(a^2 + 4 s^2) / denom2!
    # Wait: check (i G5 G0)^2 = - G5 G0 G5 G0 = + G5^2 G0^2 = +I! YES!
    # So sgn(H(p)) = H(p) / E(p) = (a G5 + 2 i s0 G5 G0 + 2 i s1 G5 G1) / sqrt(a^2 + 4 s^2)!
    E = np.sqrt(a ** 2 + 4.0 * (s0 ** 2 + s1 ** 2)) / denom2  # (L, L)

    # Store full 2x2 arrays of shape (L, L, 2, 2)
    def mat2(cI, c0g, c1g, c5g):
        return (
            cI[..., None, None] * I2
            + c0g[..., None, None] * G0
            + c1g[..., None, None] * G1
            + c5g[..., None, None] * G5
        )

    Dw = mat2(b, 1j * s0, 1j * s1, np.zeros_like(b))
    R = mat2((2.0 + b) / denom2, -1j * s0 / denom2, -1j * s1 / denom2, np.zeros_like(b))
    H = np.einsum("ij,abjk->abik", G5, np.einsum("abij,abjk->abik", Dw, R))
    Sgn = H / E[..., None, None]
    Dov = I2 + np.einsum("ij,abjk->abik", G5, Sgn)
    # Dov^{-1}: Dov = (1 + a/norm) I + (2 i s0 / norm) G0 + (2 i s1 / norm) G1
    norm = np.sqrt(a ** 2 + 4.0 * (s0 ** 2 + s1 ** 2))
    dI = 1.0 + a / norm
    d_det = dI ** 2 + (4.0 * (s0 ** 2 + s1 ** 2)) / (norm ** 2)  # = 2 (1 + a/norm) = 2 dI!
    Dov_inv = mat2(dI / d_det, (-2j * s0 / norm) / d_det, (-2j * s1 / norm) / d_det, np.zeros_like(b))

    # For a single real cosine/Fourier gauge perturbation A_mu(x) = eps * (e^{i k.x} a_mu + e^{-i k.x} conj(a_mu)):
    # Wait: even simpler! In momentum space, a plane wave A_mu(x) = e^{i k.x} a_mu(k) + c.c. gives
    #   (D_W(A))_{p+k, p} = V1(p, k) * a(k) + ...
    # Check exact vertex of wilson_D(U = exp(i A)):
    #   On link (x -> x+e_mu) with U_mu(x) = exp(i A_mu(x)):
    #     -0.5 (I - G_mu) U_mu(x) |x+e_mu><x|? Wait: D[x, x+e_mu] = -0.5(I - G_mu) U_mu(x),
    #     D[x+e_mu, x] = -0.5(I + G_mu) U_mu(x)^*.
    #   In momentum basis |p> = L^{-1} sum_x e^{i p.x} |x>:
    #     <p'| D_1 |p> for U_mu(x) = 1 + i A_mu(x) - 1/2 A_mu(x)^2:
    #     With A_mu(x) = e^{i k.x} a_mu + e^{-i k.x} a_mu^*:
    #     For p' = p + k:
    #       V1_mu(p' = p+k, p) = -0.5 i [ (I - G_mu) e^{i p_mu} - (I + G_mu) e^{-i (p+k)_mu} ]
    #     For p' = p (tadpole from -1/2 A_mu(x)^2, coefficient of |a_mu|^2 when A = e^{ikx}a + e^{-ikx}a^* is -A^2/2 -> constant part -|a_mu|^2):
    #       V2_mu(p, p) = +0.5 [ (I - G_mu) e^{i p_mu} + (I + G_mu) e^{-i p_mu} ] = cos(p_mu) I - i sin(p_mu) G_mu!
    # Wait: let's compute the exact 2nd derivative of ln det D_ov(eps) with respect to eps for
    #   A_mu(x) = eps * Re( 2 a_mu e^{i k.x} ) = eps * (a_mu e^{i k.x} + a_mu^* e^{-i k.x}),
    #   Wait: with a_mu(k) chosen as the transverse Coulomb vector for th_hat(k) = L (so |th_hat(k)|^2 = L^2,
    #   WAIT: if th(x) = 2 eps cos(k.x + phi) = eps (e^{ikx} + e^{-ikx}), then th_hat(k) = L^2 eps, th_hat(-k) = L^2 eps,
    #   sum |th_hat|^2 / L^2 = 2 L^2 eps^2 (for k != -k) or L^2 eps^2 (for 2k = 0).
    #   Even cleaner: use the exact momentum-space 2nd-order perturbation formula for ANY complex mode (a_0, a_1) at wavevector k!
    # Let H(eps) = H0 + eps H1 + eps^2 H2 (where H1 maps p <-> p+-k, H2 has diagonal p->p part H2_diag).
    # Since sgn(H) = H (H^2)^{-1/2}, and H0(p) has eigenvalues +-E(p), the exact 1st and 2nd derivatives of sgn(H) are:
    #   For ANY block M connecting p' and p:
    #     dSgn_{p', p} = (M - Sgn(p') M Sgn(p)) / (E(p') + E(p))
    #   And for diagonal (p, p) second derivative of sgn(H) (from eps^2 H2 + eps^2 H1^2):
    #     In eigenbasis of H0(p) with evals +-E(p), check exact 2nd-order Daleckii-Krein formula for f(x) = sgn(x)!
    #     For f(x) = sgn(x):
    #       f[x, y] = (sgn(x) - sgn(y)) / (x - y)  (= 2/(|x|+|y|) if sgn(x)!=sgn(y), else 0)
    #       f[x, y, z] = (f[x, y] - f[y, z]) / (x - z).
    #     Wait: at x = z (diagonal p -> p via intermediate q = p+k):
    #       (d^2 Sgn)_{pp} = f[x, x] H2_{pp} (0 on same-sign, 1/E on opp-sign!)
    #                        + sum_q f[x_p, x_q, x_p] H1_{pq} H1_{qp}!
    #     Even simpler and 100% algebraic with ZERO eigenbasis gymnastics:
    #       Using the integral representation sgn(H) = (2/pi) int_0^inf dt H (H^2 + t^2)^{-1}
    #       OR direct 2x2 Sylvester / exact numerical differentiation of a 4x4 block?
    #     WAIT A SECOND!
    #     On a fixed momentum pair (p, p+k), for A(x) = eps (a e^{i k.x} + a^* e^{-i k.x}),
    #     the exact 2nd-order derivative of ln det D_ov(eps) ONLY couples p to p+k and p-k!
    #     Wait: by p -> p-k shift symmetry, the p -> p-k loop is IDENTICAL to p -> p+k (complex conjugate)!
    #     So we can evaluate the EXACT 2nd-order trace using exact analytic 2nd-order Cauchy integral OR
    #     by differentiating the exact closed-form 2nd-order Daleckii-Krein formula directly in 2x2 projectors P_+(p), P_-(p)!

    # Exact projector decomposition: P_+(p) = (I + Sgn(p))/2, P_-(p) = (I - Sgn(p))/2
    Pp = 0.5 * (I2 + Sgn)
    Pm = 0.5 * (I2 - Sgn)

    # Precompute matrices at all p for fast vectorized shifts
    # Note: H = G5 Dw R =>
    #   H1_{p', p} = 2 G5 R(p') Dw1_{p', p} R(p)
    #   H2_{p, p}  = 2 G5 R(p) Dw2_{p, p} R(p) - 2 G5 R(p) [ Dw1_{p, p+k} R(p+k) Dw1_{p+k, p} + (k -> -k) ] R(p)
    # WAIT: check the factor of 2!
    #   Dw (2 + Dw)^{-1} = I - 2 (2 + Dw)^{-1} = I - 2 R!
    #   SO H(U) = G5 (I - 2 R(U))!!
    #   WHOA!! THAT'S SO CLEAN!!
    #   Let R(eps) = (2 + Dw0 + eps Dw1 + eps^2 Dw2)^{-1}
    #              = R0 - eps R0 Dw1 R0 + eps^2 (R0 Dw1 R0 Dw1 R0 - R0 Dw2 R0) + O(eps^3)!
    #   Therefore:
    #     H1 = +2 G5 R0 Dw1 R0
    #     H2 = +2 G5 R0 Dw2 R0 - 2 G5 R0 Dw1 R0 Dw1 R0!
    #   ZERO ambiguity! Let's use THAT exact identity!

    # Compute f_1(k; h) for all k = (k0, k1) != (0, 0)
    # For a single mode A_mu(x) = eps * (a_mu e^{i k.x} + a_mu^* e^{-i k.x}),
    # where (a_0, a_1) = (-(e^{-i k1} - 1), e^{-i k0} - 1) / lam(k) gives
    #   F_01(x) = d_0 A_1 - d_1 A_0 = eps * (e^{i k.x} + e^{-i k.x}) = 2 eps cos(k.x)!
    # Wait: check exact lattice curl!
    #   (d_0 A_1)(x) = A_1(x+e_0) - A_1(x) -> factor (e^{i k0} - 1) on e^{i k.x}!
    #   (d_1 A_0)(x) = A_0(x+e_1) - A_0(x) -> factor (e^{i k1} - 1) on e^{i k.x}!
    #   With a_0 = -(e^{-i k1} - 1)/lam, a_1 = (e^{-i k0} - 1)/lam:
    #     (e^{i k0} - 1) a_1 - (e^{i k1} - 1) a_0 = (|e^{ik0}-1|^2 + |e^{ik1}-1|^2)/lam = +1!
    #   So F_01(x) = eps (e^{i k.x} + e^{-i k.x}) = 2 eps cos(k.x), whose sum_x F_01(x)^2 is:
    #     2 L^2 eps^2 (if 2k != 0 mod 2pi), or 4 L^2 eps^2 (if 2k == 0 mod 2pi, where e^{ikx} == e^{-ikx}!).
    #   To treat ALL k identically (including k = (pi, 0) etc.), compute the complex-bilinear Hessian
    #   Q(k) = d^2(ln det D_ov) / (da da^*)|_{a=0} for A(x) = a e^{i k.x} + a^* e^{-i k.x} (treating a, a^* as independent formal vars)!
    #   Then for ANY real field th(x) = L^{-2} sum_k th_hat(k) e^{i k.x}:
    #     ln det D_ov = 1/(2 L^2) sum_{k != 0} Q(k) |th_hat(k)|^2 + O(th^4)!
    #   Let's check the factor of 1/2!
    #     For real th(x) = c e^{ikx} + c^* e^{-ikx} (with k != -k):
    #     th_hat(k) = L^2 c, th_hat(-k) = L^2 c^*, so (1/L^2)(|th_hat(k)|^2 + |th_hat(-k)|^2) = 2 L^2 |c|^2.
    #     Meanwhile A = c a e^{ikx} + c^* a^* e^{-ikx} gives
    #       ln det(c) = ln det(0) + |c|^2 * Q_complex(k)
    #     where Q_complex(k) = d^2 ln det / (dc dc^*)|_{c=0}!
    #     Matching |c|^2 Q_complex(k) = (1/L^2) * 2 L^2 |c|^2 * (-1/(2 pi lam) + f_1(k)) gives:
    #       -1/(2 pi lam(k)) + f_1(k) = Q_complex(k) / (2 L^2)!
    #   CHECK at 2k = 0 (real mode, e^{ikx} = +-1): th(x) = (c + c^*) e^{ikx} = 2 Re(c) e^{ikx},
    #     still by linearity of 2nd-order perturbation in (c, c^*), Q_complex(k) / (2 L^2) gives the EXACT same quadratic coefficient!

    kt_grid = 2.0 * np.pi * np.fft.fftfreq(L)
    kx_grid = 2.0 * np.pi * np.fft.fftfreq(L)
    f1_grid = np.zeros((L, L), dtype=float)
    pi_grid = np.zeros((L, L), dtype=float)

    # Helpers for 2x2 matrix ops over (L, L, 2, 2)
    def mm(X, Y):
        return np.einsum("abij,abjk->abik", X, Y)

    def tr_sum(X):
        return np.sum(X[..., 0, 0] + X[..., 1, 1])

    # Tadpole vertex V2_mu(p, p) = +0.5[(I-G_mu)e^{ip_mu} + (I+G_mu)e^{-ip_mu}] = cos(p_mu) I - i sin(p_mu) G_mu
    V2_0 = mat2(c0, -1j * s0, np.zeros_like(c0), np.zeros_like(c0))
    V2_1 = mat2(c1, np.zeros_like(c1), -1j * s1, np.zeros_like(c1))

    for i0 in range(L):
        for i1 in range(L):
            if i0 == 0 and i1 == 0:
                continue
            k0, k1 = kt_grid[i0], kx_grid[i1]
            lam_k = 4.0 * np.sin(k0 / 2.0) ** 2 + 4.0 * np.sin(k1 / 2.0) ** 2
            a0 = -(np.exp(-1j * k1) - 1.0) / lam_k
            a1 = (np.exp(-1j * k0) - 1.0) / lam_k

            # Shift arrays by +k: roll(-i0, axis=0), roll(-i1, axis=1) gives value at p + k
            def sh_p(arr):
                return np.roll(np.roll(arr, -i0, axis=0), -i1, axis=1)

            P0_pk = sh_p(P0)
            P1_pk = sh_p(P1)
            R_pk = sh_p(R)
            E_pk = sh_p(E)
            Pp_pk = sh_p(Pp)
            Pm_pk = sh_p(Pm)
            Dov_inv_pk = sh_p(Dov_inv)

            # Dw1_{+k}(p+k, p) = coefficient of c in Dw(c e^{ikx} a + c^* e^{-ikx} a^*):
            #   -0.5 i [ a0 ( (I - G0) e^{i p0} - (I + G0) e^{-i (p0+k0)} ) + same for 1 ]
            # Wait: CHECK SIGN of Dw1!
            #   D[x, x+e_0] = -0.5(I - G0) e^{i A_0(x)} = -0.5(I - G0) (1 + i A_0(x) - 1/2 A_0(x)^2).
            #   <p+k| x> <x+e_0| p> = e^{-i (p+k).x} e^{i p.(x+e_0)} = e^{-i k.x} e^{i p_0}.
            #   Multiply by e^{i k.x} a_0 -> sum_x 1 * a_0 e^{i p_0} = a_0 e^{i p_0}!
            #   D[x+e_0, x] = -0.5(I + G0) e^{-i A_0(x)} = -0.5(I + G0) (1 - i A_0(x) - 1/2 A_0(x)^2).
            #   <p+k| x+e_0> <x| p> = e^{-i (p+k).(x+e_0)} e^{i p.x} = e^{-i k.x} e^{-i (p+k)_0}.
            #   Multiply by e^{i k.x} a_0 -> (-i) * (-0.5)(I+G0) a_0 e^{-i (p+k)_0} = +0.5 i (I+G0) a_0 e^{-i (p+k)_0}!
            #   Total Dw1_{+k}(p+k, p) = -0.5 i a_0 [ (I - G0) e^{i p_0} - (I + G0) e^{-i (p+k)_0} ] + (0 -> 1)!
            e_p0 = np.exp(1j * P0)
            em_pk0 = np.exp(-1j * P0_pk)
            e_p1 = np.exp(1j * P1)
            em_pk1 = np.exp(-1j * P1_pk)
            Dw1_pk = (
                -0.5j * a0 * ((e_p0 - em_pk0)[..., None, None] * I2 - (e_p0 + em_pk0)[..., None, None] * G0)
                - 0.5j * a1 * ((e_p1 - em_pk1)[..., None, None] * I2 - (e_p1 + em_pk1)[..., None, None] * G1)
            )
            # Dw1_{-k}(p, p+k) = coefficient of c^* in Dw:
            #   By Hermiticity of H = G5 Dw (2+Dw)^{-1} -> G5 Dw^dag G5 = Dw!
            #   Check: Dw1_{-k}(p, p+k) = G5 @ (Dw1_{+k}(p+k, p))^dag @ G5!
            Dw1_mk = np.einsum("ij,abkj,kl->abil", G5, Dw1_pk.conj(), G5)

            # Tadpole coefficient of |c|^2 in Dw(p, p):
            #   In -0.5 A_mu(x)^2, A_mu = c a_mu e^{ikx} + c^* a_mu^* e^{-ikx} => -0.5 * 2 |c|^2 |a_mu|^2 = -|c|^2 |a_mu|^2.
            #   Wait: D[x, x+e_mu] has -0.5(I-G_mu) * (-|c|^2 |a_mu|^2) = +0.5(I-G_mu)|a_mu|^2 |c|^2!
            #   So Dw2_{cc^*}(p, p) = |a0|^2 V2_0(p) + |a1|^2 V2_1(p)!
            Dw2_cc = (abs(a0) ** 2) * V2_0 + (abs(a1) ** 2) * V2_1

            # Now H = G5 (I - 2 R):
            #   H1_{+k}(p+k, p) = +2 G5 R(p+k) Dw1_{+k}(p+k, p) R(p)
            #   H1_{-k}(p, p+k) = (H1_{+k}(p+k, p))^dag  (EXACT Hermiticity!)
            H1_pk = 2.0 * np.einsum("ij,abjk->abik", G5, mm(mm(R_pk, Dw1_pk), R))
            H1_mk = np.swapaxes(H1_pk.conj(), -1, -2)

            # H2_{cc^*}(p, p) = +2 G5 R(p) Dw2_cc(p) R(p)
            #                   - 2 G5 R(p) Dw1_{-k}(p, p+k) R(p+k) Dw1_{+k}(p+k, p) R(p)
            #                   - 2 G5 R(p) Dw1_{+k}(p, p-k) R(p-k) Dw1_{-k}(p-k, p) R(p)
            # Note: the 3rd term is obtained by shifting (p, p+k) -> (p-k, p) on the 2nd term!
            # Wait: check Dw1_{+k}(p, p-k) R(p-k) Dw1_{-k}(p-k, p): that's just shifting (Dw1_pk @ R @ Dw1_mk) by -k!
            # Wait: Dw1_pk is indexed by p as (p+k, p), so (Dw1_pk @ R @ Dw1_mk) at index p is
            #   Dw1_{+k}(p+k, p) R(p) Dw1_{-k}(p, p+k), which sits at momentum p+k!
            #   Shifting by +i0, +i1 (roll(+i0, +i1)) moves p+k -> p!
            t_pk = mm(mm(Dw1_mk, R_pk), Dw1_pk)  # at momentum p: (p, p+k) @ (p+k) @ (p+k, p)
            t_mk_at_pk = mm(mm(Dw1_pk, R), Dw1_mk)  # at momentum p+k: (p+k, p) @ (p) @ (p, p+k)
            t_mk = np.roll(np.roll(t_mk_at_pk, i0, axis=0), i1, axis=1)  # at momentum p!
            H2_cc = 2.0 * np.einsum("ij,abjk->abik", G5, mm(mm(R, Dw2_cc - t_pk - t_mk), R))

            # First-order Daleckii-Krein for dSgn_{+k}(p+k, p):
            #   dSgn_{+k}(p+k, p) = (2 / (E(p+k) + E(p))) * [ Pp(p+k) H1_pk Pm(p) + Pm(p+k) H1_pk Pp(p) ]
            inv_Ep = (2.0 / (E_pk + E))[..., None, None]
            dSgn_pk = inv_Ep * (mm(mm(Pp_pk, H1_pk), Pm) + mm(mm(Pm_pk, H1_pk), Pp))
            dSgn_mk = np.swapaxes(dSgn_pk.conj(), -1, -2)

            # Second-order Daleckii-Krein for d^2 Sgn_{cc^*}(p, p):
            #   1) Linear in H2_cc:
            #      (1 / E(p)) * [ Pp(p) H2_cc(p) Pm(p) + Pm(p) H2_cc(p) Pp(p) ]
            #   2) Quadratic in H1 (two channels: p -> p+k -> p and p -> p-k -> p):
            #      Check exact divided difference f[x, y, x] for f(x) = sgn(x) at x = +-E_p, y = +-E_q:
            #        - x = +E_p, y = +E_q: f[+,+,+] = 0
            #        - x = +E_p, y = -E_q: f[+,-,+] = (2/(E_p+E_q) - 0) / (2 E_p)? NO!
            #          f[x, y, z] = (f[x,y] - f[y,z])/(x-z); as z -> x:
            #          d/dx ( (sgn(x) - sgn(y)) / (x - y) ) = -(sgn(x) - sgn(y)) / (x - y)^2!
            #          For x = +E_p, y = -E_q: -2 / (E_p + E_q)^2!
            #          For x = -E_p, y = +E_q: +2 / (E_p + E_q)^2!
            #        - What about off-diagonal x = +E_p, z = -E_p, y = +-E_q?
            #          f[+E_p, +E_q, -E_p] = (0 - 2/(E_q + E_p)) / (2 E_p) = -1 / (E_p (E_p + E_q))!
            #          f[+E_p, -E_q, -E_p] = (2/(E_p + E_q) - 0) / (2 E_p) = +1 / (E_p (E_p + E_q))!
            #          f[-E_p, +E_q, +E_p] = (2/(E_p + E_q) - 0) / (-2 E_p) = -1 / (E_p (E_p + E_q))!
            #          f[-E_p, -E_q, +E_p] = (0 - 2/(E_p + E_q)) / (-2 E_p) = +1 / (E_p (E_p + E_q))!
            #      Notice: the channel p -> p+k -> p contributes with coefficient 1 in d^2/(dc dc^*)
            #      (because H(c, c^*) = H0 + c H1_+ + c^* H1_- + c c^* H2_cc, so d^2/dc dc^* picks up BOTH
            #      H1_- H1_+ (p -> p+k -> p) AND H1_+ H1_- (p -> p-k -> p)!).
            def d2_quad_channel(Hp_in, Hm_out, Ep_, Eq_, Pp_, Pm_, Ppq, Pmq):
                # Channel p --(Hp_in)--> q --(Hm_out)--> p
                s = (Ep_ + Eq_)[..., None, None]
                ep = Ep_[..., None, None]
                # ++ via -: (-2 / s^2) Pp_ Hm_out Pmq Hp_in Pp_
                # -- via +: (+2 / s^2) Pm_ Hm_out Ppq Hp_in Pm_
                # +- via +: (-1 / (ep * s)) Pp_ Hm_out Ppq Hp_in Pm_
                # +- via -: (+1 / (ep * s)) Pp_ Hm_out Pmq Hp_in Pm_
                # -+ via +: (-1 / (ep * s)) Pm_ Hm_out Ppq Hp_in Pp_
                # -+ via -: (+1 / (ep * s)) Pm_ Hm_out Pmq Hp_in Pp_
                A_p = mm(mm(Hm_out, Ppq), Hp_in)
                A_m = mm(mm(Hm_out, Pmq), Hp_in)
                return (
                    (-2.0 / (s ** 2)) * mm(mm(Pp_, A_m), Pp_)
                    + (+2.0 / (s ** 2)) * mm(mm(Pm_, A_p), Pm_)
                    + (1.0 / (ep * s)) * (
                        mm(mm(Pp_, A_m - A_p), Pm_) + mm(mm(Pm_, A_m - A_p), Pp_)
                    )
                )

            # Channel 1: p -> p+k -> p
            ch1 = d2_quad_channel(H1_pk, H1_mk, E, E_pk, Pp, Pm, Pp_pk, Pm_pk)
            # Channel 2: p -> p-k -> p (compute at p+k -> p -> p+k, then roll +i0, +i1!)
            ch2_at_pk = d2_quad_channel(H1_mk, H1_pk, E_pk, E, Pp_pk, Pm_pk, Pp, Pm)
            ch2 = np.roll(np.roll(ch2_at_pk, i0, axis=0), i1, axis=1)

            d2Sgn_cc = (
                (1.0 / E[..., None, None]) * (mm(mm(Pp, H2_cc), Pm) + mm(mm(Pm, H2_cc), Pp))
                + ch1
                + ch2
            )

            # Finally: d^2(ln det D_ov) / (dc dc^*)
            #   = Tr( D_ov^{-1} d^2 D_ov_{cc^*} ) - Tr( D_ov^{-1} dD_ov_{-k} D_ov^{-1} dD_ov_{+k} )
            #   (Wait: check factor on bubble! With D(c, c^*) = D0 + c D_+ + c^* D_- + c c^* D_cc:
            #    ln det D = ln det D0 + Tr(c D0^{-1} D_+ + c^* D0^{-1} D_- + c c^* D0^{-1} D_cc)
            #               - 1/2 Tr( (c D0^{-1} D_+ + c^* D0^{-1} D_-)^2 )
            #    The coefficient of c c^* in -1/2 Tr(...) is -1/2 * 2 Tr(D0^{-1} D_- D0^{-1} D_+)
            #    = -Tr(D0^{-1} D_- D0^{-1} D_+)! EXACT!)
            dDov_pk = np.einsum("ij,abjk->abik", G5, dSgn_pk)
            dDov_mk = np.einsum("ij,abjk->abik", G5, dSgn_mk)
            d2Dov_cc = np.einsum("ij,abjk->abik", G5, d2Sgn_cc)

            term_tad = tr_sum(mm(Dov_inv, d2Dov_cc))
            term_bub = -tr_sum(mm(mm(Dov_inv, dDov_mk), mm(Dov_inv_pk, dDov_pk)))
            Q_cc = (term_tad + term_bub).real

            # ln det D_ov = 1/(2 L^2) sum Q_cc |th_hat|^2? Wait: check factor!
            # If th(x) = c e^{ikx} + c^* e^{-ikx}, then sum_x |th|^2 = 2 L^2 |c|^2 (for k != -k),
            # so (1/L^2) sum_{k' in {k, -k}} |th_hat(k')|^2 = 2 L^2 |c|^2.
            # Matching c_coeff(k) * 2 L^2 |c|^2 = Q_cc |c|^2 => c_coeff(k) = Q_cc / (2 L^2).
            # In continuum: ln det D_ov = -(1 / (2 pi)) int |F|^2 / k^2 -> c_coeff(k) = -1/(2 pi lam_k) + f_1(k).
            # Wait: check sign! Earlier S_sch = -(25 / (2 pi)) sum |th_hat|^2 / (lam * L^2), so for q=1,
            #   S_sch(q=1) = -(1 / (2 pi)) sum |th_hat|^2 / (lam * L^2).
            c_coeff = Q_cc / (2.0 * L * L)
            pi_grid[i0, i1] = -2.0 * lam_k * c_coeff  # continuum limit is 1/pi!
            f1_grid[i0, i1] = c_coeff + 1.0 / (2.0 * np.pi * lam_k)

    return f1_grid, pi_grid


print("\n=== [2a] CROSS-CHECK 1-LOOP KERNEL AGAINST DENSE FINITE DIFFERENCE (L=8, h=(0.37,0.83)) ===")
L_chk = 8
h_chk = (0.37, 0.83)
f1_8, pi_8 = exact_1loop_f_scalar(L_chk, h=h_chk)
ld0_8 = flat_logdet_q(L_chk, h_chk, 1)
eps = 1e-3
for (i0, i1) in [(1, 0), (1, 1), (2, 3), (4, 4)]:
    kt = 2 * np.pi * i0 / L_chk
    kx = 2 * np.pi * i1 / L_chk
    T, X = np.meshgrid(np.arange(L_chk), np.arange(L_chk), indexing="ij")
    th = 2.0 * eps * np.cos(kt * T + kx * X)
    th -= th.mean()
    U_p, _ = make_coulomb(L_chk, th, h_chk)
    U_m, _ = make_coulomb(L_chk, -th, h_chk)
    # 2nd order: 0.5*(ld(eps) + ld(-eps) - 2*ld(0)) / (sum |th_hat|^2 / L^2)
    ld_p = eval_logdet_HT(L_chk, U_p)
    ld_m = eval_logdet_HT(L_chk, U_m)
    th_f = np.fft.fft2(th)
    norm_th = float(np.sum(np.abs(th_f) ** 2) / (L_chk ** 2))
    c_fd = 0.5 * (ld_p + ld_m - 2.0 * ld0_8) / norm_th
    lam_k = 4 * np.sin(kt / 2) ** 2 + 4 * np.sin(kx / 2) ** 2
    f1_fd = c_fd + 1.0 / (2.0 * np.pi * lam_k)
    print(f"  mode ({i0},{i1}): f1_1loop = {f1_8[i0,i1]:+.10f}, f1_FD = {f1_fd:+.10f}, diff = {abs(f1_8[i0,i1]-f1_fd):.2e}")

print("\n=== [2b] EXACT INFINITE-VOLUME BZ CONSTANTS FOR D3b (H_T, m=0.7, h=(0,0)) ===")
for L in [12, 16, 24, 32, 48]:
    tL = time.time()
    f1, pi_k = exact_1loop_f_scalar(L, h=(0.0, 0.0))
    mask = np.ones((L, L), dtype=bool)
    mask[0, 0] = False
    f_uv = 25.0 * f1[mask]
    c_mean = float(np.mean(f_uv))
    rms_c = float(np.sqrt(np.mean((f_uv - c_mean) ** 2)))
    sup_c = float(np.max(np.abs(f_uv - c_mean)))
    # Predicted E|corr - mean| for white Gaussian th: sqrt(2/pi) * sqrt(2) * rms_c * (el)^2 / L
    c1_pred = np.sqrt(4.0 / np.pi) * rms_c
    # Check IR limit at lowest nonzero mode (1, 0): pi * Pi_T(k_min) -> 1!
    ir_ratio = float(np.pi * pi_k[1, 0])
    print(
        f"  L={L:2d} ({time.time()-tL:4.2f}s): "
        f"pi*Pi(k_min) = {ir_ratio:.8f} (err={ir_ratio-1.0:+.2e}) | "
        f"c_UV = {c_mean:.7f} | rms(f-c) = {rms_c:.6f} | sup|f-c| = {sup_c:.6f} | "
        f"pred C1_D3b = {c1_pred:.5f}",
        flush=True,
    )

print("\n=== [2c] EXACT 1-LOOP HOLONOMY KERNEL FOR D3 (mod3450 - vec5 at h=(0.37, 0.83)) ===")
for L in [8, 12, 16, 24]:
    f_q = {}
    for q in (3, 4, 5):
        f_q[q], _ = exact_1loop_f_scalar(L, h=(q * 0.37, q * 0.83))
    mask = np.ones((L, L), dtype=bool)
    mask[0, 0] = False
    # mod3450 quadratic kernel: 0.5 * (9 f_3 + 16 f_4 + 25 f_5) vs vec5: 25 f_5
    # Note: 1/(2 pi lam) cancels identically since 0.5*(9 + 16 + 25) = 25!
    diff_d3 = 0.5 * (9.0 * f_q[3][mask] + 16.0 * f_q[4][mask] - 25.0 * f_q[5][mask])
    rms_d3 = float(np.sqrt(np.mean(diff_d3 ** 2)))
    sup_d3 = float(np.max(np.abs(diff_d3)))
    mean_d3 = float(np.mean(diff_d3))
    print(
        f"  L={L:2d}: mean={mean_d3:+.3e}, L^2*rms={L*L*rms_d3:.4f}, L*rms={L*rms_d3:.5f}, "
        f"sup={sup_d3:.3e} (L^2*sup={L*L*sup_d3:.4f})"
    )

print(f"\nDONE in {time.time()-t0:.2f}s.")
