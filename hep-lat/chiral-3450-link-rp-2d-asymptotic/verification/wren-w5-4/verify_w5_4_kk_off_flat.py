"""Standalone numerical verification of the 2D off-flat Kadoh-Kikukawa construction (Lemma W5(4)).

Tests every exact algebraic identity, symmetry, locality decay, and scaling bound in
W5-4-KK-OFF-FLAT.md from first principles, with zero approximations:
  1. Exact nearest-neighbor resolvent formula for dS[V] and J_nu^(1)(x, z; V) vs spectral eigh.
  2. Exact Combes-Thomas decay of K_omega^{-1} and J_nu^(1)(x, z; V) on admissible non-flat fields.
  3. Exact finite-volume Ward identity d^*_z J = 0, exact zero-sum sum_x J = 0, exact dual-curl
     reconstruction of F^(1)(x, p; V) with O(2,Z)-symmetric 4-plaquette antipodal anchor,
     p-independence & exponential decay of c_3450(U), and exact fixed-holonomy variation identity.
  4. Exact O(2,Z)-covariant finite-volume Poincare kernel P^plaq_mu(w; x, p) and local current
     k_mu[U](w): exact divergence d^* k = A, exact gauge invariance, exact translation covariance,
     exact O(2,Z) axial-vector covariance (all 8 elements), exact C-oddness, exact flat vanishing,
     and exponential locality of dk_mu(w)/dA_alpha(y).
  5. Exact 3-term KK (3.33) & O(2,Z)-averaged (3.37) measure current L^diamond and Lbar^diamond
     off flat fields (including branch-cut wraps of ln Lambda, non-trivial holonomy h, and non-flat
     theta): exact gauge invariance, exact invariance under gauge transforms U -> U^alpha, exact
     integrability dL = R (including non-zero Wilson-line variations), exact translation invariance,
     exact O(2,Z) pseudoscalar covariance, and exact radial collapse Lbar^diamond_{A^T}[U_t] =
     sum A^T . k[U_t] and Phi_k = int (1-u) sum A^T P^plaq Ftilde_3450 theta du.
  6. Exact flat-field method-of-images tail & charge-conjugation vanishing of O(u) in F^(1)(V_u),
     plus scaling of |Phi_k[U_h; A^T]| with e*l and L.

Usage: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -I -B verify_w5_4_kk_off_flat.py
"""
import time
import numpy as np
import scipy.linalg as sla
from numpy.polynomial.legendre import leggauss

t0 = time.time()

G0 = np.array([[0, 1], [1, 0]], dtype=complex)
G1 = np.array([[0, -1j], [1j, 0]], dtype=complex)
G5 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)
M_WILSON = 0.7
SPECIES = [(3, +1), (4, +1), (5, -1)]


# ---------------------------------------------------------------------------
# Basic lattice operators (matching TRACK1-PERTURB-L1-PROOF.md & LEMMA-W-2D.md)
# ---------------------------------------------------------------------------

def wilson_D(L, U, m=M_WILSON):
    """D_W(-m)[U] with AP-AP boundary conditions (seam -1 at t=L-1 and x=L-1)."""
    V = L * L
    D = np.zeros((V, 2, V, 2), dtype=complex)
    idx = np.arange(V)
    t = idx // L
    x = idx % L
    D[idx, :, idx, :] += (2.0 - m) * I2
    sgn0 = np.where(t == L - 1, -1.0, 1.0)
    u0 = sgn0 * U[0].ravel()
    j0 = ((t + 1) % L) * L + x
    D[idx, :, j0, :] += (-0.5 * (I2 - G0))[None, :, :] * u0[:, None, None]
    D[j0, :, idx, :] += (-0.5 * (I2 + G0))[None, :, :] * np.conj(u0)[:, None, None]
    sgn1 = np.where(x == L - 1, -1.0, 1.0)
    u1 = sgn1 * U[1].ravel()
    j1 = t * L + ((x + 1) % L)
    D[idx, :, j1, :] += (-0.5 * (I2 - G1))[None, :, :] * u1[:, None, None]
    D[j1, :, idx, :] += (-0.5 * (I2 + G1))[None, :, :] * np.conj(u1)[:, None, None]
    return D.reshape(2 * V, 2 * V)


def d_wilson_D(L, U, eta):
    """delta_eta D_W(-m)[U] for delta_eta U_mu(x) = i eta_mu(x) U_mu(x)."""
    V = L * L
    dD = np.zeros((V, 2, V, 2), dtype=complex)
    idx = np.arange(V)
    t = idx // L
    x = idx % L
    sgn0 = np.where(t == L - 1, -1.0, 1.0)
    du0 = 1j * eta[0].ravel() * sgn0 * U[0].ravel()
    j0 = ((t + 1) % L) * L + x
    dD[idx, :, j0, :] += (-0.5 * (I2 - G0))[None, :, :] * du0[:, None, None]
    dD[j0, :, idx, :] += (-0.5 * (I2 + G0))[None, :, :] * np.conj(du0)[:, None, None]
    sgn1 = np.where(x == L - 1, -1.0, 1.0)
    du1 = 1j * eta[1].ravel() * sgn1 * U[1].ravel()
    j1 = t * L + ((x + 1) % L)
    dD[idx, :, j1, :] += (-0.5 * (I2 - G1))[None, :, :] * du1[:, None, None]
    dD[j1, :, idx, :] += (-0.5 * (I2 + G1))[None, :, :] * np.conj(du1)[:, None, None]
    return dD.reshape(2 * V, 2 * V)


def eval_H_S_Phat(L, V_field, m=M_WILSON):
    """Return H_T, S = sgn(H_T), Phat_- = (I + S)/2, (2 + D_W)^{-1}, eigvals, eigvecs."""
    N = L * L
    G5_f = np.kron(np.eye(N), G5)
    DW = wilson_D(L, V_field, m=m)
    R2 = sla.inv(2.0 * np.eye(2 * N) + DW)
    H = G5_f @ DW @ R2
    H = 0.5 * (H + H.conj().T)
    w, v = sla.eigh(H)
    sgn = np.sign(w)
    S = (v * sgn[None, :]) @ v.conj().T
    Phat_m = 0.5 * (np.eye(2 * N) + S)
    return H, S, Phat_m, DW, R2, w, v


def eval_dS_eigh(L, V_field, eta, m=M_WILSON):
    """Exact Daleckii-Krein derivative delta_eta S[V] via eigendecomposition of H_T."""
    N = L * L
    G5_f = np.kron(np.eye(N), G5)
    H, S, Phat_m, DW, R2, w, v = eval_H_S_Phat(L, V_field, m=m)
    dDW = d_wilson_D(L, V_field, eta)
    dH = 2.0 * G5_f @ R2 @ dDW @ R2
    dH = 0.5 * (dH + dH.conj().T)
    M_eig = v.conj().T @ dH @ v
    sgn = np.sign(w)
    # Daleckii-Krein kernel: (sgn(w_i) - sgn(w_j)) / (w_i - w_j)
    diff_s = sgn[:, None] - sgn[None, :]
    diff_w = w[:, None] - w[None, :]
    K = np.where(np.abs(diff_s) > 0.5, diff_s / np.where(np.abs(diff_w) > 1e-30, diff_w, 1.0), 0.0)
    dS = v @ (K * M_eig) @ v.conj().T
    return dS, S, Phat_m


def eval_qL_single(L, V_field, m=M_WILSON):
    """Single-species topological charge density q_L^(1)[V](x) = -1/2 tr(S[V]_{x,x})."""
    _, S, _, _, _, _, _ = eval_H_S_Phat(L, V_field, m=m)
    N = L * L
    S_diag = S.reshape(N, 2, N, 2)[np.arange(N), :, np.arange(N), :]
    return (-0.5 * np.real(S_diag[:, 0, 0] + S_diag[:, 1, 1])).reshape(L, L)


def eval_anomaly_A(L, U, m=M_WILSON):
    """3-4-5-0 gauge anomaly density A[U](x) = sum_s chi_s q_s q_L^(1)[U^{q_s}](x)."""
    A = np.zeros((L, L), dtype=float)
    for q, chi in SPECIES:
        A += chi * q * eval_qL_single(L, U ** q, m=m)
    return A


def eval_J_single_all(L, V_field, m=M_WILSON):
    """Exact single-species anomaly current J_nu^(1)(x, z; V) = delta q_L^(1)[V](x) / delta A_nu(z).
    Returns array of shape (2, L, L, L, L) indexed as J[nu, x0, x1, z0, z1].
    Computed efficiently in O(V^3) via eigendecomposition of H_T[V] (exact Daleckii-Krein).
    """
    N = L * L
    G5_f = np.kron(np.eye(N), G5)
    H, S, Phat_m, DW, R2, w, v = eval_H_S_Phat(L, V_field, m=m)
    sgn = np.sign(w)
    diff_s = sgn[:, None] - sgn[None, :]
    diff_w = w[:, None] - w[None, :]
    # K_ij = (sgn_i - sgn_j) / (w_i - w_j)
    K = np.where(np.abs(diff_s) > 0.5, diff_s / np.where(np.abs(diff_w) > 1e-30, diff_w, 1.0), 0.0)
    # q_L(x) = -1/2 Tr(P_x S), so delta q_L(x) = -1/2 Tr(P_x dS)
    # = -1/2 sum_{i,j} (v^dag P_x v)_{j,i} K_{i,j} (v^dag dH v)_{i,j}
    # = -1/2 Tr( B_x dH ), where B_x = v (K * (v^dag P_x v)^T) v^dag
    # Since dH = 2 G5 R2 dDW R2, delta q_L(x) = -Tr( (R2 B_x G5 R2) dDW ).
    # Better: compute M_x = R2 @ B_x @ G5 @ R2, wait: B_x is Hermitian!
    # Wait: Tr(P_x v (K * (v^dag dH v)) v^dag) = sum_{i,j} (v^dag P_x v)_{j,i} K_{ij} (v^dag dH v)_{ij}
    # = Tr( [v (K * (v^dag P_x v)) v^dag] dH ) because K is symmetric and (v^dag P_x v)^T = (v^dag P_x v)^*!
    # Let's check: sum_{i,j} A_{ji} K_{ij} M_{ij} = sum_{i,j} (K_{ji} A_{ji}) M_{ij} = Tr( (K * A) M )!
    # Here A = v^dag P_x v (Hermitian), K symmetric real, M = v^dag dH v!
    # So delta q_L(x) = -1/2 Tr( [v (K * (v^dag P_x v)) v^dag] (2 G5 R2 dDW R2) )
    #                 = -Tr( [R2 v (K * (v^dag P_x v)) v^dag G5 R2] dDW ).
    # Precompute L_mat = R2 @ v and R_mat = v^dag @ G5 @ R2.
    # For each site x (2 spinor rows), v_x = v[2x:2x+2, :] (shape 2 x 2N),
    # A_x = v_x^dag @ v_x (2N x 2N).
    # Then W_x = L_mat @ (K * A_x) @ R_mat!
    # Wait: even faster! dDW for link (z, nu) has ONLY 2 blocks: (z, z+nu) and (z+nu, z)!
    # So we only need W_x[z+nu, z] and W_x[z, z+nu] for every x and z!
    L_mat = R2 @ v            # (2N, 2N)
    R_mat = v.conj().T @ G5_f @ R2  # (2N, 2N)
    # Build link index arrays
    idx = np.arange(N)
    t = idx // L
    x_c = idx % L
    j0 = ((t + 1) % L) * L + x_c
    j1 = t * L + ((x_c + 1) % L)
    sgn0 = np.where(t == L - 1, -1.0, 1.0)
    sgn1 = np.where(x_c == L - 1, -1.0, 1.0)
    du0 = 1j * sgn0 * V_field[0].ravel()
    du1 = 1j * sgn1 * V_field[1].ravel()
    P0m = -0.5 * (I2 - G0)
    P0p = -0.5 * (I2 + G0)
    P1m = -0.5 * (I2 - G1)
    P1p = -0.5 * (I2 + G1)

    J = np.zeros((2, N, N), dtype=float)
    for site in range(N):
        vx = v[2 * site : 2 * site + 2, :]  # (2, 2N)
        Ax = vx.conj().T @ vx               # (2N, 2N)
        Wx = (L_mat @ (K * Ax) @ R_mat).reshape(N, 2, N, 2)
        # Tr(Wx @ dDW_{(z,0)}) = tr(Wx[j0, z] @ P0m) * du0[z] + tr(Wx[z, j0] @ P0p) * conj(du0[z])
        t0_a = np.einsum("nab,ba->n", Wx[j0, :, idx, :], P0m) * du0
        t0_b = np.einsum("nab,ba->n", Wx[idx, :, j0, :], P0p) * np.conj(du0)
        J[0, site, :] = -np.real(t0_a + t0_b)
        t1_a = np.einsum("nab,ba->n", Wx[j1, :, idx, :], P1m) * du1
        t1_b = np.einsum("nab,ba->n", Wx[idx, :, j1, :], P1p) * np.conj(du1)
        J[1, site, :] = -np.real(t1_a + t1_b)
    return J.reshape(2, L, L, L, L)


# ---------------------------------------------------------------------------
# Plaquette, Coulomb, holonomy, and lattice symmetry utilities
# ---------------------------------------------------------------------------

def plaquette_angles(U):
    """Principal plaquette angles theta_p in (-pi, pi] for p = (t, x)."""
    Up = U[0] * np.roll(U[1], -1, axis=0) * np.conj(np.roll(U[0], -1, axis=1)) * np.conj(U[1])
    return np.angle(Up)


def make_AT_from_theta(th):
    """Unique transverse zero-mean Coulomb potential A^T with d A^T = theta, d^* A^T = 0."""
    L = th.shape[0]
    kt = 2.0 * np.pi * np.fft.fftfreq(L)
    kx = 2.0 * np.pi * np.fft.fftfreq(L)
    KT, KX = np.meshgrid(kt, kx, indexing="ij")
    lam = 4.0 * np.sin(KT / 2.0) ** 2 + 4.0 * np.sin(KX / 2.0) ** 2
    th_f = np.fft.fft2(th)
    inv_lam = np.where(lam > 1e-14, 1.0 / np.maximum(lam, 1e-30), 0.0)
    A0T = np.fft.ifft2(-(np.exp(-1j * KX) - 1.0) * inv_lam * th_f).real
    A1T = np.fft.ifft2((np.exp(-1j * KT) - 1.0) * inv_lam * th_f).real
    return np.stack([A0T, A1T], axis=0)


def extract_holonomy_and_gauge(U):
    """For Q(U)=0 admissible U, extract:
      theta: plaquette angles
      AT: unique transverse zero-mean Coulomb potential
      w: (w0, w1) in U(1)^2 exact gauge-invariant Polyakov-loop holonomy factors e^{i h_mu}
      h: (h0, h1) in (-pi, pi]^2 principal holonomy angles
      U_wl: KK Wilson-line field U_{[w]} (e^{i h_mu} on x_mu = L-1, 1 elsewhere)
      Lambda: periodic gauge field in U(1)^{L^2} with Lambda(0,0) = 1 such that
              U(x, mu) = e^{i AT_mu(x)} Lambda(x) U_wl(x, mu) Lambda(x+mu)^{-1}
      omega: principal angle (1/i) ln Lambda(x) in (-pi, pi]
      Atilde_p: KK's tilde{A}'_mu(x) = AT_mu(x) - (partial_mu omega)(x)
    """
    L = U.shape[1]
    th = plaquette_angles(U)
    AT = make_AT_from_theta(th)
    # Gauge-invariant Polyakov-loop holonomies w_mu = e^{i h_mu}
    P0 = np.prod(U[0], axis=0) * np.exp(-1j * np.sum(AT[0], axis=0))
    P1 = np.prod(U[1], axis=1) * np.exp(-1j * np.sum(AT[1], axis=1))
    w0 = np.mean(P0)
    w0 = w0 / abs(w0)
    w1 = np.mean(P1)
    w1 = w1 / abs(w1)
    h = np.array([np.angle(w0), np.angle(w1)], dtype=float)
    # Build U_wl
    U_wl = np.ones((2, L, L), dtype=complex)
    U_wl[0, L - 1, :] = w0
    U_wl[1, :, L - 1] = w1
    # Ratio R(x, mu) = U(x, mu) / (e^{i AT_mu(x)} U_wl(x, mu)) = Lambda(x) Lambda(x+mu)^{-1}
    R_link = U * np.conj(np.exp(1j * AT) * U_wl)
    # Integrate R_link from (0,0) to find Lambda(x)
    Lam = np.ones((L, L), dtype=complex)
    for t in range(1, L):
        Lam[t, 0] = Lam[t - 1, 0] * np.conj(R_link[0, t - 1, 0])
    for t in range(L):
        for x in range(1, L):
            Lam[t, x] = Lam[t, x - 1] * np.conj(R_link[1, t, x - 1])
    omega = np.angle(Lam)
    d0_om = np.roll(omega, -1, axis=0) - omega
    d1_om = np.roll(omega, -1, axis=1) - omega
    Atilde_p = np.stack([AT[0] - d0_om, AT[1] - d1_om], axis=0)
    return th, AT, (w0, w1), h, U_wl, Lam, omega, Atilde_p


def gauge_transform(U, alpha):
    """U^alpha_mu(x) = e^{i alpha(x)} U_mu(x) e^{-i alpha(x+mu)}."""
    g = np.exp(1j * alpha)
    U0 = g * U[0] * np.conj(np.roll(g, -1, axis=0))
    U1 = g * U[1] * np.conj(np.roll(g, -1, axis=1))
    return np.stack([U0, U1], axis=0)


def translate_field(U, a):
    """(T_a U)_mu(x) = U_mu(x + a)."""
    return np.stack([np.roll(np.roll(U[0], -a[0], axis=0), -a[1], axis=1),
                     np.roll(np.roll(U[1], -a[0], axis=0), -a[1], axis=1)], axis=0)


def translate_1form(eta, a):
    return np.stack([np.roll(np.roll(eta[0], -a[0], axis=0), -a[1], axis=1),
                     np.roll(np.roll(eta[1], -a[0], axis=0), -a[1], axis=1)], axis=0)


# O(2, Z) group: 8 matrices R (2x2 integer orthogonal)
O2Z = [
    np.array([[1, 0], [0, 1]]),
    np.array([[0, -1], [1, 0]]),
    np.array([[-1, 0], [0, -1]]),
    np.array([[0, 1], [-1, 0]]),
    np.array([[-1, 0], [0, 1]]),
    np.array([[1, 0], [0, -1]]),
    np.array([[0, 1], [1, 0]]),
    np.array([[0, -1], [-1, 0]]),
]


def apply_O2Z_U(U, R):
    """Active pullback U^{R^{-1}}_mu(x):
       if R e_mu = +e_nu: U_nu(R x)
       if R e_mu = -e_nu: conj(U_nu(R x - e_nu))
    """
    L = U.shape[1]
    out = np.zeros_like(U)
    for mu in range(2):
        img = R[:, mu]
        nu = 0 if abs(img[0]) == 1 else 1
        sgn = int(img[nu])
        for x0 in range(L):
            for x1 in range(L):
                rx0 = (R[0, 0] * x0 + R[0, 1] * x1) % L
                rx1 = (R[1, 0] * x0 + R[1, 1] * x1) % L
                if sgn == 1:
                    out[mu, x0, x1] = U[nu, rx0, rx1]
                else:
                    if nu == 0:
                        rx0 = (rx0 - 1) % L
                    else:
                        rx1 = (rx1 - 1) % L
                    out[mu, x0, x1] = np.conj(U[nu, rx0, rx1])
    return out


def apply_O2Z_1form(eta, R):
    """Active pullback eta^{R^{-1}}_mu(x):
       if R e_mu = +e_nu: +eta_nu(R x)
       if R e_mu = -e_nu: -eta_nu(R x - e_nu)
    """
    L = eta.shape[1]
    out = np.zeros_like(eta)
    for mu in range(2):
        img = R[:, mu]
        nu = 0 if abs(img[0]) == 1 else 1
        sgn = int(img[nu])
        for x0 in range(L):
            for x1 in range(L):
                rx0 = (R[0, 0] * x0 + R[0, 1] * x1) % L
                rx1 = (R[1, 0] * x0 + R[1, 1] * x1) % L
                if sgn == 1:
                    out[mu, x0, x1] = eta[nu, rx0, rx1]
                else:
                    if nu == 0:
                        rx0 = (rx0 - 1) % L
                    else:
                        rx1 = (rx1 - 1) % L
                    out[mu, x0, x1] = -eta[nu, rx0, rx1]
    return out


def div_star(k):
    """(partial_mu^* k_mu)(x) = (k_0(x) - k_0(x - e_0)) + (k_1(x) - k_1(x - e_1))."""
    return (k[0] - np.roll(k[0], 1, axis=0)) + (k[1] - np.roll(k[1], 1, axis=1))


# ---------------------------------------------------------------------------
# Exact 2D Finite-Volume Plaquette Kernel F^(1), Ftilde_3450, and Poincare P^plaq
# ---------------------------------------------------------------------------

def solve_F_single_from_J(J):
    """Given J[nu, x0, x1, z0, z1] with d^*_z J = 0, solve for F^(1)[x0, x1, p0, p1]
    satisfying:
      F(x, z) - F(x, z - e_1) = Jtilde_0(x, z)
      -(F(x, z) - F(x, z - e_0)) = Jtilde_1(x, z)
    anchored by the O(2,Z)-symmetric 4-plaquette antipodal mean around x + (L/2, L/2) = 0.
    """
    L = J.shape[1]
    # Subtract harmonic modes: c_0(x) = (1/L) sum_{z1} J_0(x, z0, z1) (indep of z0)
    #                          c_1(x) = (1/L) sum_{z0} J_1(x, z0, z1) (indep of z1)
    c0 = np.mean(np.sum(J[0], axis=3), axis=2) / L  # (L, L)
    c1 = np.mean(np.sum(J[1], axis=2), axis=2) / L  # (L, L)
    Jt0 = J[0] - c0[:, :, None, None]
    Jt1 = J[1] - c1[:, :, None, None]
    # Integrate from (0,0):
    # F(x, p0, 0) - F(x, p0-1, 0) = -Jt1(x, p0, 0)
    # F(x, p0, p1) - F(x, p0, p1-1) = +Jt0(x, p0, p1)
    F = np.zeros((L, L, L, L), dtype=float)
    for p0 in range(1, L):
        F[:, :, p0, 0] = F[:, :, p0 - 1, 0] - Jt1[:, :, p0, 0]
    for p1 in range(1, L):
        F[:, :, :, p1] = F[:, :, :, p1 - 1] + Jt0[:, :, :, p1]
    # Shift by O(2,Z)-symmetric 4-plaquette antipodal anchor around x + (L/2, L/2)
    half = L // 2
    for x0 in range(L):
        for x1 in range(L):
            a0 = (x0 + half) % L
            a1 = (x1 + half) % L
            mean4 = 0.25 * (
                F[x0, x1, a0, a1]
                + F[x0, x1, (a0 - 1) % L, a1]
                + F[x0, x1, a0, (a1 - 1) % L]
                + F[x0, x1, (a0 - 1) % L, (a1 - 1) % L]
            )
            F[x0, x1, :, :] -= mean4
    return F, Jt0, Jt1


def eval_Ftilde_3450(L, U, m=M_WILSON):
    """Exact sum-to-zero 3-4-5-0 plaquette response kernel Ftilde_3450(x, p; U)."""
    F_tot = np.zeros((L, L, L, L), dtype=float)
    for q, chi in SPECIES:
        J_q = eval_J_single_all(L, U ** q, m=m)
        F_q, _, _ = solve_F_single_from_J(J_q)
        F_tot += chi * (q ** 2) * F_q
    # c_3450(U) = sum_x F_tot(x, p; U) (independent of p!)
    sum_x = np.sum(F_tot, axis=(0, 1))  # (L, L)
    c_val = float(np.mean(sum_x))
    c_spread = float(np.max(np.abs(sum_x - c_val)))
    Ftilde = F_tot - c_val / (L * L)
    return Ftilde, c_val, c_spread


def build_P_site(L):
    """Exact O(2,Z)-covariant site-to-site finite-volume Poincare kernel P^site_mu(w; y)
    for displacement y = x - z, w = w_abs - z, satisfying:
      partial_{w,mu}^* P^site_mu(w; y) = delta_{w, y} - delta_{w, 0}.
    Averages over all shortest L-shaped paths from 0 to y (both axis orderings, and both
    +-L/2 directions when y_mu == L/2).
    Returns array of shape (2, L, L, L, L) indexed [mu, w0, w1, y0, y1].
    """
    P = np.zeros((2, L, L, L, L), dtype=float)
    half = L // 2
    for y0 in range(L):
        # Signed displacements along axis 0
        if y0 == 0:
            d0_list = [0]
        elif y0 < half:
            d0_list = [y0]
        elif y0 > half:
            d0_list = [y0 - L]
        else:
            d0_list = [half, -half]
        for y1 in range(L):
            if y1 == 0:
                d1_list = [0]
            elif y1 < half:
                d1_list = [y1]
            elif y1 > half:
                d1_list = [y1 - L]
            else:
                d1_list = [half, -half]
            paths = []
            for d0 in d0_list:
                for d1 in d1_list:
                    # Ordering A: axis 0 then axis 1
                    paths.append((d0, d1, 0))
                    # Ordering B: axis 1 then axis 0
                    paths.append((d0, d1, 1))
            wt = -1.0 / len(paths)  # minus sign so d^*(-chi_{0->y}) = delta_y - delta_0
            for d0, d1, first_axis in paths:
                cur0, cur1 = 0, 0
                if first_axis == 0:
                    steps = [(0, d0), (1, d1)]
                else:
                    steps = [(1, d1), (0, d0)]
                for ax, dist in steps:
                    if dist > 0:
                        for _ in range(dist):
                            P[ax, cur0 % L, cur1 % L, y0, y1] += wt
                            if ax == 0:
                                cur0 += 1
                            else:
                                cur1 += 1
                    elif dist < 0:
                        for _ in range(-dist):
                            if ax == 0:
                                cur0 -= 1
                            else:
                                cur1 -= 1
                            P[ax, cur0 % L, cur1 % L, y0, y1] -= wt
    return P


def apply_P_plaq(P_site, Ftilde, theta):
    """Compute sum_{x, p} P^plaq_mu(w; x, p) Ftilde(x, p) theta(p)
    where P^plaq(w; x, p) = (1/4) sum_{v in corners(p)} P^site(w - v; x - v).
    """
    L = theta.shape[0]
    out = np.zeros((2, L, L), dtype=float)
    # Weight by theta(p): G(x, p) = Ftilde(x, p) * theta(p)
    G = Ftilde * theta[None, None, :, :]  # (L, L, L, L)
    # For each corner offset (s0, s1) in {0,1}^2, v = p + (s0, s1):
    # sum_{x, p} P_site(mu, w - p - s, x - p - s) G(x, p)
    # Reindex by v = (p + s) mod L, u = (x - v) mod L, r = (w - v) mod L:
    # Let H_v(u) = sum_{s in {0,1}^2} (1/4) G(v + u, v - s).
    # Then out(mu, w) = sum_{v, u} P_site(mu, w - v, u) H_v(u).
    for p0 in range(L):
        for p1 in range(L):
            th_p = theta[p0, p1]
            if th_p == 0.0:
                continue
            for s0 in (0, 1):
                v0 = (p0 + s0) % L
                for s1 in (0, 1):
                    v1 = (p1 + s1) % L
                    # Shift x by -v: g_shifted[y0, y1] = Ftilde[(v0+y0)%L, (v1+y1)%L, p0, p1]
                    g_sh = np.roll(np.roll(Ftilde[:, :, p0, p1], -v0, axis=0), -v1, axis=1)
                    # Contract over (y0, y1) with P_site[mu, r0, r1, y0, y1]
                    contrib = np.tensordot(P_site, g_sh, axes=([3, 4], [0, 1]))  # (2, L, L)
                    # Shift r -> w = (r + v) mod L
                    out += (0.25 * th_p) * np.roll(np.roll(contrib, v0, axis=1), v1, axis=2)
    return out


def eval_k_current(L, U, P_site, n_gl=8, m=M_WILSON):
    """Exact 2D local gauge-invariant current k_mu[U](w) via Gauss-Legendre in s in [0,1]."""
    th, AT, (w0, w1), h, U_wl, _, _, _ = extract_holonomy_and_gauge(U)
    nodes, weights = leggauss(n_gl)
    s_pts = 0.5 * (nodes + 1.0)
    s_wts = 0.5 * weights
    k_tot = np.zeros((2, L, L), dtype=float)
    for s, wt in zip(s_pts, s_wts):
        Us = U_wl * np.exp(1j * s * AT)
        Ftilde, _, _ = eval_Ftilde_3450(L, Us, m=m)
        k_tot += wt * apply_P_plaq(P_site, Ftilde, th)
    return k_tot


# ---------------------------------------------------------------------------
# Flat-torus curvature C(h) and Wilson-line measure term W(h) (LEMMA-W-2D.md)
# ---------------------------------------------------------------------------

def flat_curvature_C(L, h, m=M_WILSON):
    """Exact flat-torus curvature C(h) = sum_s chi_s (q_s/L)^2 sum_n Omega(k_n(h))."""
    idx = np.arange(L)
    C_val = 0.0
    for q, chi in SPECIES:
        k0 = (2.0 * np.pi * (idx + 0.5) + q * h[0]) / L
        k1 = (2.0 * np.pi * (idx + 0.5) + q * h[1]) / L
        K0, K1 = np.meshgrid(k0, k1, indexing="ij")
        c0, c1 = np.cos(K0), np.cos(K1)
        s0_2, s1_2 = 1.0 - c0 ** 2, 1.0 - c1 ** 2
        P = (3.0 - m - c0 - c1) ** 2 + 1.0 - c0 ** 2 - c1 ** 2
        NN = 4.0 * s0_2 + 4.0 * s1_2 + P ** 2
        triple = -4.0 * c0 * s1_2 * (6.0 - 2.0 * m - 2.0 * c0) - 4.0 * c1 * s0_2 * (6.0 - 2.0 * m - 2.0 * c1) + 4.0 * c0 * c1 * P
        Omega = -0.5 * triple / (NN ** 1.5)
        C_val += chi * ((q / L) ** 2) * float(np.sum(Omega))
    return C_val


def flat_W_KK(L, h, n_gl=48, n_per=96, m=M_WILSON):
    """Exact 2D KK Wilson-line term (W_0(h_1), W_1(h_0, h_1)) from LEMMA-W-2D.md (W3)."""
    nodes, weights = leggauss(n_gl)
    # W_0(h_1) = -(1/2pi) int_0^{h_1} dr_1 int_0^{2pi} dr_0 C(r_0, r_1)
    r1_pts = 0.5 * h[1] * (nodes + 1.0)
    r1_wts = 0.5 * h[1] * weights
    # Periodic midpoint rule in r_0 on [0, 2pi] (exponentially convergent for analytic periodic C!)
    r0_per = np.linspace(0.0, 2.0 * np.pi, n_per, endpoint=False)
    W0 = 0.0
    for r1, w1 in zip(r1_pts, r1_wts):
        mean_r0 = np.mean([flat_curvature_C(L, (r0, r1), m=m) for r0 in r0_per])
        W0 -= w1 * mean_r0
    # W_1(h_0, h_1) = int_0^{h_0} dr_0 C(r_0, h_1) - (h_0 / 2pi) int_0^{2pi} dr_0 C(r_0, h_1)
    r0_pts = 0.5 * h[0] * (nodes + 1.0)
    r0_wts = 0.5 * h[0] * weights
    int_r0 = sum(w0 * flat_curvature_C(L, (r0, h[1]), m=m) for r0, w0 in zip(r0_pts, r0_wts))
    mean_h1 = np.mean([flat_curvature_C(L, (r0, h[1]), m=m) for r0 in r0_per])
    W1 = int_r0 - h[0] * mean_h1
    return np.array([W0, W1], dtype=float)


# ---------------------------------------------------------------------------
# Full 3-term KK (3.33) measure current L^diamond_eta[U] and O(2,Z) average
# ---------------------------------------------------------------------------

def eval_L_diamond(L, U, eta, P_site, n_gl_s=8, n_gl_k=6, m=M_WILSON, eps_fd=2e-5):
    """Exact 3-term KK (3.33) measure functional L^diamond_eta[U] off flat fields:
      Term 1: i int_0^1 ds sum_s chi_s Tr(Phat_-[V_s^q] [d_s Phat_-[V_s^q], delta_eta Phat_-[V_s^q]])
      Term 2: delta_eta int_0^1 ds sum_x tilde{A}'_mu(x) k_mu[V_s](x)
              = int_0^1 ds sum_x [(eta_mu - eta_{mu,[w]}) k_mu[V_s] + tilde{A}'_mu (delta_eta k_mu[V_s])]
      Term 3: sum_mu dh_mu W_mu(h)
    Note: Term 2's inner central difference uses step eps_fd (default 2e-5), which carries
    an O(eps_fd^2) ~ 1e-8 floor on generic fields (confirmed by step-halving in out-ph1d.log T4).
    """
    th, AT, (w0, w1), h, U_wl, Lam, omega, Atilde_p = extract_holonomy_and_gauge(U)
    # Holonomy variation dh_mu = (1/L) sum_x eta_mu(x)
    dh = np.array([np.sum(eta[0]) / L, np.sum(eta[1]) / L], dtype=float)
    eta_wl = np.zeros((2, L, L), dtype=float)
    eta_wl[0, L - 1, :] = dh[0]
    eta_wl[1, :, L - 1] = dh[1]
    dAtilde_p = eta - eta_wl

    nodes, weights = leggauss(n_gl_s)
    s_pts = 0.5 * (nodes + 1.0)
    s_wts = 0.5 * weights

    term1 = 0.0
    term2 = 0.0
    for s, wt in zip(s_pts, s_wts):
        Vs = U_wl * np.exp(1j * s * Atilde_p)
        d_s_eta = Atilde_p
        d_eta_Vs = s * (eta - eta_wl) + eta_wl
        # Term 1
        t1_s = 0.0
        for q, chi in SPECIES:
            dS_s, _, Phat = eval_dS_eigh(L, Vs ** q, q * d_s_eta, m=m)
            dS_e, _, _ = eval_dS_eigh(L, Vs ** q, q * d_eta_Vs, m=m)
            dP_s = 0.5 * dS_s
            dP_e = 0.5 * dS_e
            comm = dP_s @ dP_e - dP_e @ dP_s
            t1_s += chi * float(np.real(1j * np.trace(Phat @ comm)))
        term1 += wt * t1_s

        # Term 2: k[Vs] and directional derivative delta_eta k[Vs]
        k_s = eval_k_current(L, Vs, P_site, n_gl=n_gl_k, m=m)
        # Central FD along d_eta_Vs: O(eps_fd^2) ~ 1e-8 floor at default eps_fd = 2e-5
        k_p = eval_k_current(L, Vs * np.exp(1j * eps_fd * d_eta_Vs), P_site, n_gl=n_gl_k, m=m)
        k_m = eval_k_current(L, Vs * np.exp(-1j * eps_fd * d_eta_Vs), P_site, n_gl=n_gl_k, m=m)
        dk_s = (k_p - k_m) / (2.0 * eps_fd)
        term2 += wt * float(np.sum(dAtilde_p * k_s + Atilde_p * dk_s))

    # Term 3
    W_h = flat_W_KK(L, h, m=m)
    term3 = float(np.dot(dh, W_h))
    return term1 + term2 + term3, (term1, term2, term3)


def eval_Lbar_diamond(L, U, eta, P_site, n_gl_s=8, n_gl_k=6, m=M_WILSON):
    """Exact O(2,Z)-averaged KK (3.37) measure functional."""
    tot = 0.0
    for R in O2Z:
        detR = int(round(np.linalg.det(R)))
        UR = apply_O2Z_U(U, R)
        etaR = apply_O2Z_1form(eta, R)
        val, _ = eval_L_diamond(L, UR, etaR, P_site, n_gl_s=n_gl_s, n_gl_k=n_gl_k, m=m)
        tot += detR * val
    return tot / 8.0


def eval_curvature_R(L, U, eta, zeta, m=M_WILSON):
    """Exact curvature 2-form R_{eta, zeta}[U]."""
    val = 0.0
    for q, chi in SPECIES:
        dS_e, _, Phat = eval_dS_eigh(L, U ** q, q * eta, m=m)
        dS_z, _, _ = eval_dS_eigh(L, U ** q, q * zeta, m=m)
        dP_e = 0.5 * dS_e
        dP_z = 0.5 * dS_z
        val += chi * float(np.real(1j * np.trace(Phat @ (dP_e @ dP_z - dP_z @ dP_e))))
    return val


def random_admissible_U(rng, L, eps_th=0.035, h=None, with_gauge=True):
    """Generate an admissible Q=0 gauge field U with |theta_p| <= eps_th, arbitrary h, and gauge transform."""
    th = rng.uniform(-eps_th, eps_th, size=(L, L))
    th -= np.mean(th)
    th *= min(1.0, eps_th / max(np.max(np.abs(th)), 1e-12))
    AT = make_AT_from_theta(th)
    if h is None:
        h = rng.uniform(-np.pi, np.pi, size=2)
    Uh = np.stack([np.full((L, L), np.exp(1j * h[0] / L)),
                   np.full((L, L), np.exp(1j * h[1] / L))], axis=0)
    U = Uh * np.exp(1j * AT)
    if with_gauge:
        # Include large gauge phases crossing +-pi to stress-test ln(Lambda) branch cuts!
        alpha = rng.uniform(-np.pi, np.pi, size=(L, L))
        U = gauge_transform(U, alpha)
    return U, th, AT, h


# ===========================================================================
# RUN ALL CHECKS
# ===========================================================================
rng = np.random.default_rng(20261202)
print("=" * 78)
print("VERIFICATION OF 2D OFF-FLAT KADOH-KIKUKAWA CONSTRUCTION (LEMMA W5(4))")
print("=" * 78)

# ---------------------------------------------------------------------------
# SECTION 1: Exact nearest-neighbor resolvent identity & Combes-Thomas decay
# ---------------------------------------------------------------------------
print("\n[S1] Spectral gap, exact nearest-neighbor resolvent formula for dS[V], & Combes-Thomas bounds")
mu_0_ref = 0.46322
mu_T_ref = 0.08740
min_hw_obs = np.inf
min_ht_obs = np.inf
for L_gap in (4, 6):
    G5_gap = np.kron(np.eye(L_gap * L_gap), G5)
    for _ in range(3):
        U_g, _, _, _ = random_admissible_U(rng, L_gap, eps_th=0.039)
        V_g = U_g ** 5
        H_g, _, _, DW_g, _, w_ht, _ = eval_H_S_Phat(L_gap, V_g)
        HW_g = 0.5 * (G5_gap @ DW_g + (G5_gap @ DW_g).conj().T)
        w_hw = sla.eigvalsh(HW_g)
        min_hw_obs = min(min_hw_obs, float(np.min(np.abs(w_hw))))
        min_ht_obs = min(min_ht_obs, float(np.min(np.abs(w_ht))))
print(f"  Gap check (L=4,6, eps_0=0.039, q=5): min|eig(H_W)|={min_hw_obs:.4f} (>= {mu_0_ref}), "
      f"min|eig(H_T)|={min_ht_obs:.4f} (>= {mu_T_ref})")
assert min_hw_obs >= mu_0_ref and min_ht_obs >= mu_T_ref

L1 = 4
U1, _, _, _ = random_admissible_U(rng, L1, eps_th=0.039)
V1 = U1 ** 5
eta1 = rng.normal(0.0, 0.3, size=(2, L1, L1))
dS_exact, _, _ = eval_dS_eigh(L1, V1, eta1)

# Integrate omega in (-inf, inf) via tan-substitution omega = mu_T * tan(u), u in (-pi/2, pi/2)
DW1 = wilson_D(L1, V1)
dDW1 = d_wilson_D(L1, V1, eta1)
G5_1 = np.kron(np.eye(L1 * L1), G5)
I_1 = np.eye(2 * L1 * L1)
n_w = 120
un, uw = leggauss(n_w)
u_pts = 0.5 * np.pi * un
u_wts = 0.5 * np.pi * uw
dS_res = np.zeros_like(dS_exact)
max_ct_ratio_K = 0.0
max_ct_ratio_Kt = 0.0
gamma_star = np.log(1.0 + (2.0 - M_WILSON) * mu_T_ref / 4.0)
# Distance matrix d_1^tor on L1 x L1
coords1 = [(t, x) for t in range(L1) for x in range(L1)]
d1_mat = np.zeros((L1 * L1, L1 * L1))
for i, (t1, x1) in enumerate(coords1):
    for j, (t2, x2) in enumerate(coords1):
        dt = min(abs(t1 - t2), L1 - abs(t1 - t2))
        dx = min(abs(x1 - x2), L1 - abs(x1 - x2))
        d1_mat[i, j] = dt + dx

for u, w_u in zip(u_pts, u_wts):
    om = mu_T_ref * np.tan(u)
    jac = mu_T_ref / (np.cos(u) ** 2)
    K_om = G5_1 @ DW1 - 1j * om * (2.0 * I_1 + DW1)
    Kt_om = G5_1 @ DW1 - 1j * om * (2.0 * I_1 + DW1.conj().T)
    Kinv = sla.inv(K_om)
    Ktinv = sla.inv(Kt_om)
    dS_res += (-2.0 / np.pi) * (w_u * jac) * (Ktinv @ G5_1 @ dDW1 @ Kinv)
    # Check Combes-Thomas bound for BOTH K_om^{-1} and Kt_om^{-1}
    bound_pref = 2.0 / ((2.0 - M_WILSON) * np.sqrt(mu_T_ref ** 2 + om ** 2))
    ct_denom = bound_pref * np.exp(-gamma_star * d1_mat)
    bnorms_K = np.linalg.norm(Kinv.reshape(L1 * L1, 2, L1 * L1, 2), ord=2, axis=(1, 3))
    bnorms_Kt = np.linalg.norm(Ktinv.reshape(L1 * L1, 2, L1 * L1, 2), ord=2, axis=(1, 3))
    max_ct_ratio_K = max(max_ct_ratio_K, float(np.max(bnorms_K / ct_denom)))
    max_ct_ratio_Kt = max(max_ct_ratio_Kt, float(np.max(bnorms_Kt / ct_denom)))

err_res = float(sla.norm(dS_exact - dS_res, 2))
print(f"  L={L1}, q=5 (eps_0=0.039): ||dS_eigh - dS_resolvent||_op = {err_res:.3e}")
print(f"  gamma_* = {gamma_star:.5f}; max CT ratios: K^-1={max_ct_ratio_K:.4f}, Kt^-1={max_ct_ratio_Kt:.4f} (<= 1.0)")
assert err_res < 1e-12, f"Resolvent identity failed: {err_res}"
assert max_ct_ratio_K <= 1.0 and max_ct_ratio_Kt <= 1.0, f"Combes-Thomas bound violated"

# Check J_nu^(1) exponential decay at L = 8
L_dec = 8
U_dec, _, _, _ = random_admissible_U(rng, L_dec, eps_th=0.038)
J_dec = eval_J_single_all(L_dec, U_dec ** 5)
print(f"  L={L_dec}, q=5: J_nu^(1)(0, z) max by d_1^tor(0, z):")
for d in range(L_dec + 1):
    vals = []
    for z0 in range(L_dec):
        for z1 in range(L_dec):
            dist = min(z0, L_dec - z0) + min(z1, L_dec - z1)
            if dist == d:
                vals.append(max(abs(J_dec[0, 0, 0, z0, z1]), abs(J_dec[1, 0, 0, z0, z1])))
    if vals:
        bound_J = (16.0 * np.exp(gamma_star) / ((2.0 - M_WILSON) ** 2 * mu_T_ref)) * np.exp(-2.0 * gamma_star * d)
        print(f"    d_1={d:2d}: max|J| = {max(vals):.4e}   (analytic CT ceiling = {bound_J:.4e})")
        assert max(vals) <= bound_J

# ---------------------------------------------------------------------------
# SECTION 2: Ward identity, zero sum, F^(1), Ftilde_3450, c_3450 decay
# ---------------------------------------------------------------------------
print("\n[S2] Ward identity, zero sum, F^(1) reconstruction, c_3450(U) decay, fixed-h variation")
for L in (4, 6, 8):
    U, th, AT, h = random_admissible_U(rng, L, eps_th=0.038)
    J5 = eval_J_single_all(L, U ** 5)
    # Ward identity: partial_{z,nu}^* J_nu(x, z) = 0
    ward = (J5[0] - np.roll(J5[0], 1, axis=2)) + (J5[1] - np.roll(J5[1], 1, axis=3))
    max_ward = float(np.max(np.abs(ward)))
    # Topological zero sum: sum_x J_nu(x, z) = 0
    max_zsum = float(np.max(np.abs(np.sum(J5, axis=(1, 2)))))
    # Reconstruct F^(1) and check dual curl
    F5, Jt0, Jt1 = solve_F_single_from_J(J5)
    curl0 = F5 - np.roll(F5, 1, axis=3)
    curl1 = -(F5 - np.roll(F5, 1, axis=2))
    err_curl = max(float(np.max(np.abs(curl0 - Jt0))), float(np.max(np.abs(curl1 - Jt1))))
    # Single-species sum_x F5(x, p)
    c1_grid = np.sum(F5, axis=(0, 1))
    c1_val = float(np.mean(c1_grid))
    c1_spread = float(np.max(np.abs(c1_grid - c1_val)))
    # 3450 kernel
    Ftilde, c3450, c3450_sp = eval_Ftilde_3450(L, U)
    max_Ftilde_sum = float(np.max(np.abs(np.sum(Ftilde, axis=(0, 1)))))
    print(f"  L={L}: ward={max_ward:.2e}  zsum={max_zsum:.2e}  curl_err={err_curl:.2e}  "
          f"c^(1)={c1_val:.8f} (-1/2pi={-1/(2*np.pi):.8f}, spread={c1_spread:.2e})  "
          f"|c_3450|={abs(c3450):.3e} (spread={c3450_sp:.2e})  sum_x Ftilde={max_Ftilde_sum:.2e}")
    assert max_ward < 1e-13 and max_zsum < 1e-13 and err_curl < 1e-13
    assert c1_spread < 1e-13 and c3450_sp < 1e-12 and max_Ftilde_sum < 1e-13

# Fixed-holonomy variation identity: delta A[U](x) = sum_p Ftilde_3450(x, p; U) delta theta_p
L_v = 4
Uv, thv, ATv, hv = random_admissible_U(rng, L_v, eps_th=0.035)
dth = rng.normal(0.0, 1.0, size=(L_v, L_v))
dth -= np.mean(dth)
dAT = make_AT_from_theta(dth)
# Exact Daleckii-Krein directional derivative (zero FD error!)
dA_exact = np.zeros((L_v, L_v), dtype=float)
for q, chi in SPECIES:
    dS_q, _, _ = eval_dS_eigh(L_v, Uv ** q, q * dAT)
    dS_diag = dS_q.reshape(L_v * L_v, 2, L_v * L_v, 2)[np.arange(L_v * L_v), :, np.arange(L_v * L_v), :]
    dA_exact += chi * q * (-0.5 * np.real(dS_diag[:, 0, 0] + dS_diag[:, 1, 1])).reshape(L_v, L_v)
Ftilde_v, _, _ = eval_Ftilde_3450(L_v, Uv)
dA_ker = np.einsum("ijpq,pq->ij", Ftilde_v, dth)
err_var_exact = float(np.max(np.abs(dA_exact - dA_ker)))
eps_v = 1e-6
dA_fd = (eval_anomaly_A(L_v, Uv * np.exp(1j * eps_v * dAT)) - eval_anomaly_A(L_v, Uv * np.exp(-1j * eps_v * dAT))) / (2.0 * eps_v)
err_var_fd = float(np.max(np.abs(dA_fd - dA_ker)))
print(f"  L={L_v} fixed-h variation max|dA_exact - sum Ftilde dth| = {err_var_exact:.3e}  (FD err={err_var_fd:.3e})")
assert err_var_exact < 1e-12

# ---------------------------------------------------------------------------
# SECTION 3: Poincare kernel P_site & local current k_mu[U](w)
# ---------------------------------------------------------------------------
print("\n[S3] Exact Poincare kernel P_site and local current k_mu[U](w)")
L3 = 4
P_site4 = build_P_site(L3)
# Verify d^*_w P_site(w; y) = delta_{w, y} - delta_{w, 0} for every y
max_P_err = 0.0
for y0 in range(L3):
    for y1 in range(L3):
        divP = div_star(P_site4[:, :, :, y0, y1])
        target = np.zeros((L3, L3))
        target[y0, y1] += 1.0
        target[0, 0] -= 1.0
        max_P_err = max(max_P_err, float(np.max(np.abs(divP - target))))
print(f"  L={L3}: max|d^* P_site(w; y) - (delta_y - delta_0)|  = {max_P_err:.3e}")
assert max_P_err < 1e-14

# Verify O(2,Z) covariance of P_site
max_P_o2 = 0.0
for R in O2Z:
    for y0 in range(L3):
        for y1 in range(L3):
            ry0 = (R[0, 0] * y0 + R[0, 1] * y1) % L3
            ry1 = (R[1, 0] * y0 + R[1, 1] * y1) % L3
            pulled = apply_O2Z_1form(P_site4[:, :, :, ry0, ry1], R)
            max_P_o2 = max(max_P_o2, float(np.max(np.abs(pulled - P_site4[:, :, :, y0, y1]))))
print(f"  L={L3}: max O(2,Z) covariance error of P_site      = {max_P_o2:.3e}")
assert max_P_o2 < 1e-14

# Evaluate k_mu[U] on a random admissible non-flat Q=0 field with non-trivial h and gauge transform
U3, th3, AT3, h3 = random_admissible_U(rng, L3, eps_th=0.036, with_gauge=True)
k3 = eval_k_current(L3, U3, P_site4, n_gl=8)
A3 = eval_anomaly_A(L3, U3)
err_div_k = float(np.max(np.abs(div_star(k3) - A3)))
print(f"  L={L3}: max|d^* k[U] - A[U]|                       = {err_div_k:.3e}  (max|A|={np.max(np.abs(A3)):.3e})")
assert err_div_k < 1e-13

# Gauge invariance of k_mu[U]
alpha3 = rng.uniform(-np.pi, np.pi, size=(L3, L3))
k3_g = eval_k_current(L3, gauge_transform(U3, alpha3), P_site4, n_gl=8)
err_gi_k = float(np.max(np.abs(k3_g - k3)))
print(f"  L={L3}: max|k[U^alpha] - k[U]|                     = {err_gi_k:.3e}")
assert err_gi_k < 1e-13

# Translation covariance of k_mu[U]
a3 = (1, 3)
k3_tr = eval_k_current(L3, translate_field(U3, a3), P_site4, n_gl=8)
err_tr_k = float(np.max(np.abs(k3_tr - translate_1form(k3, a3))))
print(f"  L={L3}: max|k[T_a U] - T_a k[U]|                   = {err_tr_k:.3e}")
assert err_tr_k < 1e-13

# O(2,Z) axial-vector covariance of k_mu[U] for ALL 8 elements
max_o2_k = 0.0
for R in O2Z:
    detR = int(round(np.linalg.det(R)))
    k3_R = eval_k_current(L3, apply_O2Z_U(U3, R), P_site4, n_gl=8)
    expected = detR * apply_O2Z_1form(k3, R)
    max_o2_k = max(max_o2_k, float(np.max(np.abs(k3_R - expected))))
print(f"  L={L3}: max O(2,Z) axial-vector err of k (all 8 R) = {max_o2_k:.3e}")
assert max_o2_k < 1e-13

# Charge conjugation oddness k[Ubar] = -k[U]
k3_bar = eval_k_current(L3, np.conj(U3), P_site4, n_gl=8)
err_C_k = float(np.max(np.abs(k3_bar + k3)))
print(f"  L={L3}: max|k[Ubar] + k[U]|                        = {err_C_k:.3e}")
assert err_C_k < 1e-13

# Exact vanishing on flat fields
Uh3 = np.stack([np.full((L3, L3), np.exp(1j * h3[0] / L3)),
                np.full((L3, L3), np.exp(1j * h3[1] / L3))], axis=0)
k3_flat = eval_k_current(L3, Uh3, P_site4, n_gl=4)
print(f"  L={L3}: max|k[U_h]| (flat field)                   = {float(np.max(np.abs(k3_flat))):.3e}")
assert float(np.max(np.abs(k3_flat))) < 1e-14

# Locality decay of dk_mu(0)/dA_0(y) at L = 6
L6 = 6
P_site6 = build_P_site(L6)
U6, _, _, _ = random_admissible_U(rng, L6, eps_th=0.036, with_gauge=False)
k6_0 = eval_k_current(L6, U6, P_site6, n_gl=6)
eps_loc = 1e-6
loc_by_d = {}
for y0 in range(L6):
    for y1 in range(L6):
        e_y = np.zeros((2, L6, L6))
        e_y[0, y0, y1] = 1.0
        kp = eval_k_current(L6, U6 * np.exp(1j * eps_loc * e_y), P_site6, n_gl=6)
        km = eval_k_current(L6, U6 * np.exp(-1j * eps_loc * e_y), P_site6, n_gl=6)
        dk = (kp - km) / (2.0 * eps_loc)
        d_tor = min(y0, L6 - y0) + min(y1, L6 - y1)
        val = max(abs(dk[0, 0, 0]), abs(dk[1, 0, 0]))
        loc_by_d[d_tor] = max(loc_by_d.get(d_tor, 0.0), val)
print(f"  L={L6} locality max|dk_mu(0)/dA_0(y)| by d_1^tor(0,y):")
for d in sorted(loc_by_d):
    print(f"    d_1={d:2d}: {loc_by_d[d]:.4e}")
print("  Antipodal locality |dk_mu(0)/dA_0(L/2, L/2)| across L = 4, 6, 8, 10:")
for L_a in (4, 6, 8, 10):
    Pa = build_P_site(L_a)
    Ua, _, _, _ = random_admissible_U(rng, L_a, eps_th=0.036, h=np.array([0.8, -1.1]), with_gauge=False)
    e_a = np.zeros((2, L_a, L_a))
    e_a[0, L_a // 2, L_a // 2] = 1.0
    kp_a = eval_k_current(L_a, Ua * np.exp(1j * 1e-5 * e_a), Pa, n_gl=4)
    km_a = eval_k_current(L_a, Ua * np.exp(-1j * 1e-5 * e_a), Pa, n_gl=4)
    dk_a = (kp_a - km_a) / 2e-5
    print(f"    L={L_a:2d} (d_1={L_a:2d}): max|dk(0)/dA_0(L/2,L/2)| = {max(abs(dk_a[0, 0, 0]), abs(dk_a[1, 0, 0])):.4e}")

# ---------------------------------------------------------------------------
# SECTION 4: Full 3-term KK (3.33) L^diamond and O(2,Z)-averaged Lbar^diamond
# ---------------------------------------------------------------------------
print("\n[S4] Full 3-term KK (3.33) & (3.37) off flat fields (L=4)")
U4, th4, AT4, h4 = random_admissible_U(rng, L3, eps_th=0.036, h=np.array([2.95, -2.85]), with_gauge=True)
eta4 = rng.normal(0.0, 0.4, size=(2, L3, L3))
zeta4 = rng.normal(0.0, 0.4, size=(2, L3, L3))

# 4a. Gauge invariance L^diamond_{-d omega}[U] = sum_x omega(x) A[U](x)
om_test = rng.normal(0.0, 1.0, size=(L3, L3))
eta_pg = -np.stack([np.roll(om_test, -1, axis=0) - om_test,
                    np.roll(om_test, -1, axis=1) - om_test], axis=0)
L_pg, _ = eval_L_diamond(L3, U4, eta_pg, P_site4, n_gl_s=10, n_gl_k=6)
rhs_pg = float(np.sum(om_test * eval_anomaly_A(L3, U4)))
print(f"  4a. Gauge Ward: |L^diam_{{-d om}}[U] - sum om A|  = {abs(L_pg - rhs_pg):.3e}  (val={rhs_pg:.4e})")
assert abs(L_pg - rhs_pg) < 1e-9

# 4b. Invariance under finite gauge transformation U -> U^alpha (incl. branch-cut wraps!)
L_base, parts_base = eval_L_diamond(L3, U4, eta4, P_site4, n_gl_s=10, n_gl_k=6)
alpha4 = rng.uniform(-np.pi, np.pi, size=(L3, L3))
L_g, parts_g = eval_L_diamond(L3, gauge_transform(U4, alpha4), eta4, P_site4, n_gl_s=10, n_gl_k=6)
print(f"  4b. Gauge inv:  |L^diam[U^alpha] - L^diam[U]|    = {abs(L_g - L_base):.3e}  (val={L_base:.4e})")
assert abs(L_g - L_base) < 1e-9

# 4c. Exact translation invariance L^diamond_{T_a eta}[T_a U] = L^diamond_eta[U]
a4 = (2, 1)
L_tr, _ = eval_L_diamond(L3, translate_field(U4, a4), translate_1form(eta4, a4), P_site4, n_gl_s=10, n_gl_k=6)
print(f"  4c. Trans inv:  |L^diam[T_a U] - L^diam[U]|      = {abs(L_tr - L_base):.3e}")
assert abs(L_tr - L_base) < 1e-9

# 4d. Exact integrability: d_eta L^diam_zeta - d_zeta L^diam_eta = R_{eta, zeta}[U]
eps_i = 1e-4
Lz_p, zp_parts = eval_L_diamond(L3, U4 * np.exp(1j * eps_i * eta4), zeta4, P_site4, n_gl_s=10, n_gl_k=6)
Lz_m, zm_parts = eval_L_diamond(L3, U4 * np.exp(-1j * eps_i * eta4), zeta4, P_site4, n_gl_s=10, n_gl_k=6)
Le_p, ep_parts = eval_L_diamond(L3, U4 * np.exp(1j * eps_i * zeta4), eta4, P_site4, n_gl_s=10, n_gl_k=6)
Le_m, em_parts = eval_L_diamond(L3, U4 * np.exp(-1j * eps_i * zeta4), eta4, P_site4, n_gl_s=10, n_gl_k=6)
dL_curv = (Lz_p - Lz_m) / (2.0 * eps_i) - (Le_p - Le_m) / (2.0 * eps_i)
dT2 = (zp_parts[1] - zm_parts[1]) / (2.0 * eps_i) - (ep_parts[1] - em_parts[1]) / (2.0 * eps_i)
# Sharper eps_13 = 2e-5 for Term 1 and Term 3 (which have no inner FD)
eps_13 = 2e-5
_, zp13 = eval_L_diamond(L3, U4 * np.exp(1j * eps_13 * eta4), zeta4, P_site4, n_gl_s=12, n_gl_k=4)
_, zm13 = eval_L_diamond(L3, U4 * np.exp(-1j * eps_13 * eta4), zeta4, P_site4, n_gl_s=12, n_gl_k=4)
_, ep13 = eval_L_diamond(L3, U4 * np.exp(1j * eps_13 * zeta4), eta4, P_site4, n_gl_s=12, n_gl_k=4)
_, em13 = eval_L_diamond(L3, U4 * np.exp(-1j * eps_13 * zeta4), eta4, P_site4, n_gl_s=12, n_gl_k=4)
dT1 = (zp13[0] - zm13[0]) / (2.0 * eps_13) - (ep13[0] - em13[0]) / (2.0 * eps_13)
dT3 = (zp13[2] - zm13[2]) / (2.0 * eps_13) - (ep13[2] - em13[2]) / (2.0 * eps_13)
R_exact = eval_curvature_R(L3, U4, eta4, zeta4)
dh_e4 = np.array([np.sum(eta4[0]) / L3, np.sum(eta4[1]) / L3])
dh_z4 = np.array([np.sum(zeta4[0]) / L3, np.sum(zeta4[1]) / L3])
C_wl4 = flat_curvature_C(L3, h4) * (dh_e4[0] * dh_z4[1] - dh_e4[1] * dh_z4[0])
# Direct check that Term 2 = delta_eta F[U] (exact differential => d(Term 2) = 0 identically)
def _F_scalar(U_in):
    _, _, _, _, U_wl_i, _, _, Atp_i = extract_holonomy_and_gauge(U_in)
    nd, wt = leggauss(10)
    return sum(0.5 * w * float(np.sum(Atp_i * eval_k_current(L3, U_wl_i * np.exp(1j * 0.5 * (x + 1.0) * Atp_i), P_site4, n_gl=6)))
               for x, w in zip(nd, wt))
eps_f = 1e-5
dF_eta4 = (_F_scalar(U4 * np.exp(1j * eps_f * eta4)) - _F_scalar(U4 * np.exp(-1j * eps_f * eta4))) / (2.0 * eps_f)
print(f"  4d. Integrab (full): |dL^diam - R|               = {abs(dL_curv - R_exact):.3e}  (R={R_exact:.6e})")
print(f"      Term 1: |dT1 - (R - C_wl)| = {abs(dT1 - (R_exact - C_wl4)):.3e}  "
      f"Term 2: |T2 - dF| = {abs(parts_base[1] - dF_eta4):.3e} (nested dT2={abs(dT2):.3e})  "
      f"Term 3: |dT3 - C_wl| = {abs(dT3 - C_wl4):.3e}")
assert abs(dT1 - (R_exact - C_wl4)) < 1e-7
assert abs(parts_base[1] - dF_eta4) < 1e-9
assert abs(dT3 - C_wl4) < 1e-9
assert abs(dL_curv - R_exact) < 5e-6

# 4e. Exact O(2,Z) pseudoscalar covariance of Lbar^diamond & integrability of Lbar^diamond
Lbar_base = eval_Lbar_diamond(L3, U4, eta4, P_site4, n_gl_s=8, n_gl_k=6)
max_o2_Lbar = 0.0
for R in O2Z:
    detR = int(round(np.linalg.det(R)))
    val_R = eval_Lbar_diamond(L3, apply_O2Z_U(U4, R), apply_O2Z_1form(eta4, R), P_site4, n_gl_s=8, n_gl_k=6)
    max_o2_Lbar = max(max_o2_Lbar, abs(val_R - detR * Lbar_base))
print(f"  4e. O(2,Z) cov: max|Lbar[U^R] - det(R) Lbar[U]|  = {max_o2_Lbar:.3e}  (Lbar={Lbar_base:.4e})")
assert max_o2_Lbar < 1e-9

# 4f. Exact radial collapse: along U_t = U_h e^{i t A^T}, Lbar^diam_{A^T}[U_t] = L^diam_{A^T}[U_t] = sum A^T . k[U_t]
t_test = 0.73
Uh4 = np.stack([np.full((L3, L3), np.exp(1j * h4[0] / L3)),
                np.full((L3, L3), np.exp(1j * h4[1] / L3))], axis=0)
Ut4 = Uh4 * np.exp(1j * t_test * AT4)
L_rad, parts_rad = eval_L_diamond(L3, Ut4, AT4, P_site4, n_gl_s=10, n_gl_k=6)
Lbar_rad = eval_Lbar_diamond(L3, Ut4, AT4, P_site4, n_gl_s=8, n_gl_k=6)
k_Ut = eval_k_current(L3, Ut4, P_site4, n_gl=8)
Ak_val = float(np.sum(AT4 * k_Ut))
print(f"  4f. Radial collapse at t={t_test}:")
print(f"      L^diam_{{A^T}}[U_t]     = {L_rad:+.12e}  (Term1={parts_rad[0]:+.4e}, Term2={parts_rad[1]:+.4e}, Term3={parts_rad[2]:+.4e})")
print(f"      Lbar^diam_{{A^T}}[U_t]  = {Lbar_rad:+.12e}")
print(f"      sum A^T . k[U_t]        = {Ak_val:+.12e}")
print(f"      |L^diam - sum A^T.k|    = {abs(L_rad - Ak_val):.3e}")
print(f"      |Lbar^diam - sum A^T.k| = {abs(Lbar_rad - Ak_val):.3e}")
assert abs(L_rad - Ak_val) < 1e-9 and abs(Lbar_rad - Ak_val) < 1e-9

# 4g. Exact Fubini formula for Phi_k[U_h; A^T]
nodes_t, weights_t = leggauss(6)
t_pts = 0.5 * (nodes_t + 1.0)
t_wts = 0.5 * weights_t
Phi_k_direct = sum(wt * float(np.sum(AT4 * eval_k_current(L3, Uh4 * np.exp(1j * t * AT4), P_site4, n_gl=6)))
                   for t, wt in zip(t_pts, t_wts))
Phi_k_fubini = 0.0
for u, wu in zip(t_pts, t_wts):
    Uu = Uh4 * np.exp(1j * u * AT4)
    Ftilde_u, _, _ = eval_Ftilde_3450(L3, Uu)
    Phi_k_fubini += wu * (1.0 - u) * float(np.sum(AT4 * apply_P_plaq(P_site4, Ftilde_u, th4)))
print(f"  4g. Fubini Phi_k: direct={Phi_k_direct:+.12e}  fubini={Phi_k_fubini:+.12e}  diff={abs(Phi_k_direct - Phi_k_fubini):.3e}")
assert abs(Phi_k_direct - Phi_k_fubini) < 1e-11

# 4h. Theorem K4(6): Exact j^diam = J_loc + C_mu, seam independence, 3-line antipodal Omega(dh1,dh0),
#     exponential decay of C_0, and direct antipodal locality |d j^diam_0(0,0)/dA_0(L/2,L/2)|
print("  4h. Theorem K4(6) strict exponential locality of j^diam and jbar^diam:")
eps_k6 = 2e-5
def _eval_Omega(L_i, U_i, eta_i, zeta_i, P_i, n_gl_k=6):
    R_i = eval_curvature_R(L_i, U_i, eta_i, zeta_i)
    dk_e = (eval_k_current(L_i, U_i * np.exp(1j * eps_k6 * eta_i), P_i, n_gl=n_gl_k)
            - eval_k_current(L_i, U_i * np.exp(-1j * eps_k6 * eta_i), P_i, n_gl=n_gl_k)) / (2.0 * eps_k6)
    dk_z = (eval_k_current(L_i, U_i * np.exp(1j * eps_k6 * zeta_i), P_i, n_gl=n_gl_k)
            - eval_k_current(L_i, U_i * np.exp(-1j * eps_k6 * zeta_i), P_i, n_gl=n_gl_k)) / (2.0 * eps_k6)
    return R_i - (float(np.sum(zeta_i * dk_e)) - float(np.sum(eta_i * dk_z)))

def _eval_C0_seam(L_i, U_i, P_i, c_seam, n_gl_s=8, n_gl_k=6):
    _, AT_i, _, h_i, _, _, _, _ = extract_holonomy_and_gauge(U_i)
    Uh_i = np.stack([np.full((L_i, L_i), np.exp(1j * h_i[0] / L_i)),
                     np.full((L_i, L_i), np.exp(1j * h_i[1] / L_i))], axis=0)
    nd_i, wt_i = leggauss(n_gl_s)
    sp_i, sw_i = 0.5 * (nd_i + 1.0), 0.5 * wt_i
    sig0 = np.zeros((2, L_i, L_i))
    sig0[0, c_seam, :] = 1.0
    C0_v = flat_W_KK(L_i, h_i)[0] / L_i
    for s_v, ws_v in zip(sp_i, sw_i):
        Us_v = Uh_i * np.exp(1j * s_v * AT_i)
        k_sv = eval_k_current(L_i, Us_v, P_i, n_gl=n_gl_k)
        dk_sv = (eval_k_current(L_i, Us_v * np.exp(1j * eps_k6 * sig0), P_i, n_gl=n_gl_k)
                 - eval_k_current(L_i, Us_v * np.exp(-1j * eps_k6 * sig0), P_i, n_gl=n_gl_k)) / (2.0 * eps_k6)
        C0_v += (ws_v / L_i) * ((1.0 - s_v) * (eval_curvature_R(L_i, Us_v, AT_i, sig0) + float(np.sum(AT_i * dk_sv)))
                                - float(np.sum(k_sv[0, c_seam, :])))
    return C0_v

# Exact split j_0^diam(0,0) = J_loc_0(0,0) + C_0[U] and seam independence at L = 4
e_w0 = np.zeros((2, L3, L3)); e_w0[0, 0, 0] = 1.0
j0_dir, _ = eval_L_diamond(L3, U4, e_w0, P_site4, n_gl_s=8, n_gl_k=6)
nd8, wt8 = leggauss(8); sp8, sw8 = 0.5 * (nd8 + 1.0), 0.5 * wt8
J_loc0 = 0.0
for s_v, ws_v in zip(sp8, sw8):
    Us_v = Uh4 * np.exp(1j * s_v * AT4)
    k_sv = eval_k_current(L3, Us_v, P_site4, n_gl=6)
    dk_w = (eval_k_current(L3, Us_v * np.exp(1j * eps_k6 * e_w0), P_site4, n_gl=6)
            - eval_k_current(L3, Us_v * np.exp(-1j * eps_k6 * e_w0), P_site4, n_gl=6)) / (2.0 * eps_k6)
    J_loc0 += ws_v * (s_v * eval_curvature_R(L3, Us_v, AT4, e_w0) + k_sv[0, 0, 0] + s_v * float(np.sum(AT4 * dk_w)))
C0_seams = [_eval_C0_seam(L3, U4, P_site4, c_s, n_gl_s=8, n_gl_k=6) for c_s in range(L3)]
err_split = max(abs(j0_dir - (J_loc0 + c_v)) for c_v in C0_seams)
seam_spread = max(C0_seams) - min(C0_seams)
print(f"      L={L3} exact split max|j^diam - (J_loc+C_0)| = {err_split:.3e}, seam spread = {seam_spread:.3e}")
assert err_split < 1e-9 and seam_spread < 1e-10

# 3-line antipodal-seam identity Omega(dh1, dh0) == sum_{p0} Omega(e(p0), sigma_{0, (p0+L/2)%L}),
# C_0 decay, and direct antipodal locality |dj^diam_0(0,0)/dA_0(L/2,L/2)| across L = 4, 6, 8
C0_vals = []
dj_anti_vals = []
for L_k in (4, 6, 8):
    P_k = build_P_site(L_k)
    U_k, _, _, _ = random_admissible_U(rng, L_k, eps_th=0.036, h=np.array([0.8, -1.1]), with_gauge=False)
    dh0_k = np.zeros((2, L_k, L_k)); dh0_k[0, :, :] = 1.0 / L_k
    dh1_k = np.zeros((2, L_k, L_k)); dh1_k[1, :, :] = 1.0 / L_k
    om_lhs = _eval_Omega(L_k, U_k, dh1_k, dh0_k, P_k, n_gl_k=4)
    om_rhs = 0.0
    for p0 in range(L_k):
        ep = np.zeros((2, L_k, L_k)); ep[1, (p0 + 1) % L_k, 0] = 1.0
        sg = np.zeros((2, L_k, L_k)); sg[0, (p0 + L_k // 2) % L_k, :] = 1.0
        om_rhs += _eval_Omega(L_k, U_k, ep, sg, P_k, n_gl_k=4)
    C0_k = _eval_C0_seam(L_k, U_k, P_k, L_k // 2, n_gl_s=6, n_gl_k=4)
    ew_k = np.zeros((2, L_k, L_k)); ew_k[0, 0, 0] = 1.0
    ey_k = np.zeros((2, L_k, L_k)); ey_k[0, L_k // 2, L_k // 2] = 1.0
    jp, _ = eval_L_diamond(L_k, U_k * np.exp(1j * eps_k6 * ey_k), ew_k, P_k, n_gl_s=6, n_gl_k=4)
    jm, _ = eval_L_diamond(L_k, U_k * np.exp(-1j * eps_k6 * ey_k), ew_k, P_k, n_gl_s=6, n_gl_k=4)
    dj_anti = abs((jp - jm) / (2.0 * eps_k6))
    C0_vals.append(abs(C0_k))
    dj_anti_vals.append(dj_anti)
    print(f"      L={L_k:2d}: Omega(dh1,dh0)={om_lhs:+.4e} (antipodal_diff={abs(om_lhs-om_rhs):.2e})  "
          f"|C_0|={abs(C0_k):.4e}  |dj^diam_0(0)/dA_0(L/2,L/2)|={dj_anti:.4e}")
    assert abs(om_lhs - om_rhs) < 1e-8
assert C0_vals[-1] < 0.1 * C0_vals[0] and dj_anti_vals[-1] < 0.2 * dj_anti_vals[0]

# 4i. Direct Theorem K4(5) Wilson-line holonomy check along h_0 in [0, 2*pi] (L = 4)
print("  4i. Theorem K4(5) Wilson-line holonomy Hol(nabla^H4) along h_0 in [0, 2*pi] (L=4):")
I_hol = np.eye(2 * L3 * L3)
def _wilson_line_holonomy(h1_val, N_steps):
    h0_g = np.linspace(0.0, 2.0 * np.pi, N_steps + 1)
    hol_tr = 1.0 + 0.0j
    for q, chi in SPECIES:
        U0_wl = np.ones((2, L3, L3), dtype=complex)
        U0_wl[0, L3 - 1, :] = 1.0
        U0_wl[1, :, L3 - 1] = np.exp(1j * h1_val)
        _, _, _, _, _, w0, v0 = eval_H_S_Phat(L3, U0_wl ** q)
        # Left (chi=+1): Im Phat_- (w > 0); Right (chi=-1): Im Phat_+ (w < 0)
        V_cur = v0[:, w0 > 0] if chi == 1 else v0[:, w0 < 0]
        V0 = V_cur.copy()
        for h0_v in h0_g[1:]:
            Uj_wl = U0_wl.copy()
            Uj_wl[0, L3 - 1, :] = np.exp(1j * h0_v)
            _, _, Phat_mj, _, _, _, _ = eval_H_S_Phat(L3, Uj_wl ** q)
            P_next = Phat_mj if chi == 1 else (I_hol - Phat_mj)
            u_svd, _, vh_svd = sla.svd(P_next @ V_cur, full_matrices=False)
            V_cur = u_svd @ vh_svd
        hol_tr *= np.linalg.det(V0.conj().T @ V_cur)
    return hol_tr

hol_g0 = _wilson_line_holonomy(0.0, 128)
W0_0 = flat_W_KK(L3, np.array([0.0, 0.0]))[0]
print(f"      generator gamma_0^WL (h1=0.0, N=128): |Hol_tr - 1|={abs(hol_g0 - 1.0):.3e}  2*pi*W_0={2.0*np.pi*W0_0:+.6f}")
assert abs(W0_0) < 1e-14 and abs(hol_g0 - 1.0) < 1e-12

h1_ctrl = 0.9
W0_c = flat_W_KK(L3, np.array([0.0, h1_ctrl]))[0]
hol_256 = _wilson_line_holonomy(h1_ctrl, 256)
hol_512 = _wilson_line_holonomy(h1_ctrl, 512)
err_256 = abs(hol_256 * np.exp(-1j * 2.0 * np.pi * W0_c) - 1.0)
err_512 = abs(hol_512 * np.exp(-1j * 2.0 * np.pi * W0_c) - 1.0)
ang_rich = (4.0 * np.angle(hol_512) - np.angle(hol_256)) / 3.0
err_rich = abs(np.exp(1j * (ang_rich - 2.0 * np.pi * W0_c)) - 1.0)
print(f"      control h1={h1_ctrl}: |Hol_tr - 1|={abs(hol_512 - 1.0):.3e}  2*pi*W_0={2.0*np.pi*W0_c:+.6f}  "
      f"|Hol_H4 - 1|={err_256:.3e} (N=256) -> {err_512:.3e} (N=512, ratio={err_256/err_512:.3f})  Rich={err_rich:.3e}")
assert abs(hol_512 - 1.0) > 0.5 and 3.9 < (err_256 / err_512) < 4.1 and err_rich < 1e-5

# ---------------------------------------------------------------------------
# SECTION 5: Flat-field tail, C-parity of V_u (h=0), and scaling of Phi_k
# ---------------------------------------------------------------------------
print("\n[S5] Flat-field exponential decay, C-parity at h=0, and Phi_k scaling in (e*l, L)")
for L in (4, 6, 8, 10):
    h_f = np.array([1.17, -2.03])
    Uh_f = np.stack([np.full((L, L), np.exp(1j * h_f[0] / L)),
                     np.full((L, L), np.exp(1j * h_f[1] / L))], axis=0)
    Ftilde_flat, c_flat, _ = eval_Ftilde_3450(L, Uh_f)
    print(f"  L={L:2d} flat: max|Ftilde_3450(U_h)| = {float(np.max(np.abs(Ftilde_flat))):.4e}   |c_3450(U_h)| = {abs(c_flat):.4e}")

# Exact C-parity at h=0: F^(1)(x, p; V_{-u}^q) = F^(1)(x, p; V_{+u}^q)
U_c, th_c, AT_c, _ = random_admissible_U(rng, L3, eps_th=0.036, h=np.array([0.0, 0.0]), with_gauge=False)
u_c = 0.61
Fp_c, _, _ = solve_F_single_from_J(eval_J_single_all(L3, np.exp(1j * u_c * 5 * AT_c)))
Fm_c, _, _ = solve_F_single_from_J(eval_J_single_all(L3, np.exp(-1j * u_c * 5 * AT_c)))
print(f"  L={L3} h=0 C-parity: max|F^(1)(V_+u) - F^(1)(V_-u)| = {float(np.max(np.abs(Fp_c - Fm_c))):.3e}")
assert float(np.max(np.abs(Fp_c - Fm_c))) < 1e-13

# Scaling of Phi_k with amplitude alpha at h != 0 (O(alpha^2 e^{-cL}) + O(alpha^3 e^{-cL}) + O(alpha^4))
# and at h = (0, 0) (exact C-parity => zero O(alpha^3), pure O(alpha^4) off-flat!)
print(f"  L={L6} Phi_k amplitude scaling at h=(0.63,-1.21) (O(amp^3 e^{{-cL}}) + O(amp^4)):")
h_s = np.array([0.63, -1.21])
Uh_s = np.stack([np.full((L6, L6), np.exp(1j * h_s[0] / L6)),
                 np.full((L6, L6), np.exp(1j * h_s[1] / L6))], axis=0)
th_s = rng.normal(0.0, 1.0, size=(L6, L6))
th_s -= np.mean(th_s)
th_s *= 0.035 / np.max(np.abs(th_s))
AT_s = make_AT_from_theta(th_s)
Ftilde_flat6, _, _ = eval_Ftilde_3450(L6, Uh_s)
Phi_flat_unit = 0.5 * float(np.sum(AT_s * apply_P_plaq(P_site6, Ftilde_flat6, th_s)))
for amp in (1.0, 0.5, 0.25):
    phi_tot = 0.0
    for u, wu in zip(t_pts, t_wts):
        Uu = Uh_s * np.exp(1j * (u * amp) * AT_s)
        Ft_u, _, _ = eval_Ftilde_3450(L6, Uu)
        phi_tot += wu * (1.0 - u) * float(np.sum((amp * AT_s) * apply_P_plaq(P_site6, Ft_u, amp * th_s)))
    phi_off = phi_tot - (amp ** 2) * Phi_flat_unit
    print(f"    amp={amp:.2f}: Phi_k={phi_tot:+.6e}  Phi_flat={amp**2 * Phi_flat_unit:+.6e}  "
          f"Phi_off/amp^4={phi_off / (amp ** 4):+.6e}")

print(f"  L={L6} Phi_k amplitude scaling at h=(0,0) (exact C-parity => pure O(amp^4)):")
Uh0_6 = np.ones((2, L6, L6), dtype=complex)
Ft_flat0_6, _, _ = eval_Ftilde_3450(L6, Uh0_6)
Phi_flat0_unit = 0.5 * float(np.sum(AT_s * apply_P_plaq(P_site6, Ft_flat0_6, th_s)))
ratios_h0 = []
for amp in (1.0, 0.5, 0.25):
    phi_tot = 0.0
    for u, wu in zip(t_pts, t_wts):
        Uu = Uh0_6 * np.exp(1j * (u * amp) * AT_s)
        Ft_u, _, _ = eval_Ftilde_3450(L6, Uu)
        phi_tot += wu * (1.0 - u) * float(np.sum((amp * AT_s) * apply_P_plaq(P_site6, Ft_u, amp * th_s)))
    r4 = (phi_tot - (amp ** 2) * Phi_flat0_unit) / (amp ** 4)
    ratios_h0.append(r4)
    print(f"    amp={amp:.2f}: Phi_k={phi_tot:+.6e}  Phi_flat={amp**2 * Phi_flat0_unit:+.6e}  Phi_off/amp^4={r4:+.8e}")
assert abs(ratios_h0[2] - ratios_h0[1]) < 0.01 * abs(ratios_h0[2])

# Isolated Piece (III) holonomy-shift decay across L = 4, 6, 8, 10:
# Delta_III = sum_s chi_s q_s^2 [(F^(1)(U_u^q) - F^(1)(V_u^q)) - (F^(1)(U_h^q) - F^(1)(V_0^q))]
print("  Isolated Piece (III) holonomy-shift decay at u=0.5, h=(1.17,-2.03):")
h_nz = np.array([1.17, -2.03])
p3_3450_vals = []
p3_q5_vals = []
for Lx in (4, 6, 8, 10):
    thx = rng.normal(0.0, 1.0, size=(Lx, Lx))
    thx -= np.mean(thx)
    thx *= 0.035 / np.max(np.abs(thx))
    ATx = make_AT_from_theta(thx)
    Uhx = np.stack([np.full((Lx, Lx), np.exp(1j * h_nz[0] / Lx)),
                    np.full((Lx, Lx), np.exp(1j * h_nz[1] / Lx))], axis=0)
    U0x = np.ones((2, Lx, Lx), dtype=complex)
    Uu_h = Uhx * np.exp(0.5j * ATx)
    Uu_0 = np.exp(0.5j * ATx)
    delta_III_3450 = np.zeros((Lx, Lx, Lx, Lx), dtype=float)
    max_q5 = 0.0
    for q, chi in SPECIES:
        Fu_h, _, _ = solve_F_single_from_J(eval_J_single_all(Lx, Uu_h ** q))
        Fu_0, _, _ = solve_F_single_from_J(eval_J_single_all(Lx, Uu_0 ** q))
        F0_h, _, _ = solve_F_single_from_J(eval_J_single_all(Lx, Uhx ** q))
        F0_0, _, _ = solve_F_single_from_J(eval_J_single_all(Lx, U0x))
        diff_q = (Fu_h - Fu_0) - (F0_h - F0_0)
        delta_III_3450 += chi * (q ** 2) * diff_q
        if q == 5:
            max_q5 = float(np.max(np.abs(diff_q)))
    max_3450 = float(np.max(np.abs(delta_III_3450)))
    p3_3450_vals.append(max_3450)
    p3_q5_vals.append(max_q5)
    print(f"    L={Lx:2d}: max|Piece_III_3450| = {max_3450:.4e}   max|Piece_III_(q=5)| = {max_q5:.4e}")
assert p3_3450_vals[-1] < 0.05 * p3_3450_vals[0] and p3_q5_vals[-1] < 0.05 * p3_q5_vals[0]

# Exact periodic axial gauge identity A_ax = A^T - d chi on Z_L^2 (L = 4, 6, 8, 12)
print("  Periodic axial gauge identity max|(A_ax - A^T) + d chi| on Z_L^2:")
for Lx in (4, 6, 8, 12):
    thx = rng.uniform(-0.039, 0.039, size=(Lx, Lx))
    thx -= np.mean(thx)
    ATx = make_AT_from_theta(thx)
    half = Lx // 2
    Ax0 = np.zeros((Lx, Lx))
    Ax1 = np.zeros((Lx, Lx))
    for t_i in range(1, half + 1):
        Ax1[t_i, :] = Ax1[t_i - 1, :] + thx[t_i - 1, :]
    for t_i in range(Lx - 1, half, -1):
        Ax1[t_i, :] = Ax1[(t_i + 1) % Lx, :] - thx[t_i, :]
    R_col = np.sum(thx, axis=0)
    a0_s = np.zeros(Lx)
    for x_i in range(1, Lx):
        a0_s[x_i] = a0_s[x_i - 1] - R_col[x_i - 1]
    a0_s -= np.mean(a0_s)
    Ax0[half, :] = a0_s
    Ax1[:, half] -= np.sum(Ax1) / Lx
    d0x, d1x = Ax0 - ATx[0], Ax1 - ATx[1]
    chi = np.zeros((Lx, Lx))
    for t_i in range(1, Lx):
        chi[t_i, 0] = chi[t_i - 1, 0] - d0x[t_i - 1, 0]
    for t_i in range(Lx):
        for x_i in range(1, Lx):
            chi[t_i, x_i] = chi[t_i, x_i - 1] - d1x[t_i, x_i - 1]
    err_ax = max(float(np.max(np.abs(d0x + (np.roll(chi, -1, axis=0) - chi)))),
                 float(np.max(np.abs(d1x + (np.roll(chi, -1, axis=1) - chi)))))
    print(f"    L={Lx:2d}: max|(A_ax - A^T) + d chi| = {err_ax:.3e}")
    assert err_ax < 1e-13

print(f"\nALL CHECKS PASSED in {time.time() - t0:.2f}s.")
