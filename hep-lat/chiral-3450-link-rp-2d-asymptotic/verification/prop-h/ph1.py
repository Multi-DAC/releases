"""Prop H, Day 1 (Clawd, 2026-12-02). Prop H: Z_3450[theta U] = conj Z_3450[U] at Q = 0 (TRACK1-STATEMENT l.109).
theta = link reflection x_0 -> L - 1 - x_0 (H6); AP-AP, H_T kernel, m = 0.7 (H3); measure H4 = 2D KK (3.33)/(3.37)
as built in W5-4 v2.1 (Wren). The reduction being tested (see DAY1.md):
  (a) a fixed unitary Pc = Pi_theta (x) gamma_1 intertwines: D_W[theta U] = Pc D_W[U] Pc^dag, H_T[theta U] = -Pc H_T[U] Pc^dag,
      so Phat_-[theta U] = Pc Phat_+[U] Pc^dag (chirality flips) and D_ov[theta U] = Pc D_ov[U] Pc^dag. No AP sign appears,
      since theta maps the sites {0..L-1} onto themselves and a boundary-crossing hop onto a boundary-crossing hop.
  (b) the averaged current is theta-odd: Lbar_{theta eta}[theta U] = -Lbar_eta[U] (from K4(4): translations + det-weighted
      O(2,Z)); and it is chi-odd: flipping every chi flips Lbar. So theta carries the 3450 measure onto the chirality-flipped
      theory's measure.
  (c) pairing: per species, the Berry-transported Weyl determinants of the two chiralities multiply to det D_ov times a
      U-independent constant, so Z^tr_{-chi} = const * conj Z^tr_chi. Tested here at the integrated (determinant) level:
      rho_s(U) := Z^tr_s[theta U] / conj Z^tr_s[U] (transport from U = 1 along t -> e^{i t A} and along its theta image)
      must equal its basepoint value rho_s(1) = Z_s[1] / conj Z_s[1] for every U.
Mutants: gamma_0 for gamma_1 in Pc; theta without the one-site translation; unaveraged L-diamond; average without det R;
Z[theta U] against Z[U] instead of conj Z[U].
Run: OPENBLAS_NUM_THREADS=1 python -B ph1.py [T1 T2 T3] > out-ph1.log
"""
import sys
import time
import numpy as np

import os; SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_w5_4_kk_off_flat_v2_1.py")
src = open(SRC, encoding="utf-8").read()
cut = src.index("# RUN ALL CHECKS")
W = {"__name__": "w54"}
exec(compile(src[:cut], SRC, "exec"), W)   # Wren's definitions only (her file runs its checks at top level)

G0, G1, G5, I2 = W["G0"], W["G1"], W["G5"], W["I2"]
M = 0.7
SPECIES = [(3, 1), (4, 1), (5, -1)]
t0 = time.time()


def theta_sites(L):
    """perm[x] = index of theta x, x = x0*L + x1."""
    return np.array([((L - 1 - x0) % L) * L + x1 for x0 in range(L) for x1 in range(L)])


def theta_U(U):
    """(theta U)_0(x) = conj U_0(theta x - e0), (theta U)_1(x) = U_1(theta x); theta x = (L-1-x0, x1)."""
    L = U.shape[1]
    out = np.zeros_like(U)
    for x0 in range(L):
        for x1 in range(L):
            out[0, x0, x1] = np.conj(U[0, (L - 2 - x0) % L, x1])
            out[1, x0, x1] = U[1, (L - 1 - x0) % L, x1]
    return out


def theta_eta(eta):
    L = eta.shape[1]
    out = np.zeros_like(eta)
    for x0 in range(L):
        for x1 in range(L):
            out[0, x0, x1] = -eta[0, (L - 2 - x0) % L, x1]
            out[1, x0, x1] = eta[1, (L - 1 - x0) % L, x1]
    return out


def Pc_matrix(L, spin=G1, translate=True):
    V = L * L
    P = np.zeros((2 * V, 2 * V), complex)
    for x0 in range(L):
        for x1 in range(L):
            a = x0 * L + x1
            b = (((L - 1 - x0) if translate else (-x0)) % L) * L + x1
            P[2 * a:2 * a + 2, 2 * b:2 * b + 2] = spin      # (Pc psi)(x) = spin psi(theta x)
    return P


def ops(L, U):
    """D_W, H_T, S, Phat_-, D_ov = 1 + g5 S for link field U (complex array (2, L, L))."""
    H, S, Pm, DW, R2, w, v = W["eval_H_S_Phat"](L, U)
    G5F = np.kron(np.eye(L * L), G5)
    return DW, H, S, Pm, np.eye(2 * L * L) + G5F @ S, np.min(np.abs(w))


def rand_field(rng, L, a=0.25):
    """Random U(1) field, link angles uniform in (-a, a) (admissible-sized plaquettes for a ~ 0.05; larger a stresses algebra)."""
    return np.exp(1j * rng.uniform(-a, a, size=(2, L, L)))


# ------------------------------------------------------------------ T1
def T1():
    print("T1  intertwiner Pc = Pi_theta (x) gamma_1 (AP-AP, H_T, m = 0.7)")
    rng = np.random.default_rng(1)
    for L in (4, 6):
        worst = {"DW": 0, "HT": 0, "Phat": 0, "Dov": 0}
        mut = {"gamma_0": 1e9, "no translation": 1e9}
        for _ in range(3):
            U = rand_field(rng, L, 0.6)
            for q, chi in SPECIES:
                Uq, tUq = U ** q, theta_U(U) ** q
                assert np.allclose(theta_U(U) ** q, theta_U(U ** q))
                DW, H, S, Pm, Dov, _ = ops(L, Uq)
                tDW, tH, tS, tPm, tDov, _ = ops(L, tUq)
                Pc = Pc_matrix(L)
                Pp = np.eye(2 * L * L) - Pm
                worst["DW"] = max(worst["DW"], np.max(np.abs(tDW - Pc @ DW @ Pc.conj().T)))
                worst["HT"] = max(worst["HT"], np.max(np.abs(tH + Pc @ H @ Pc.conj().T)))
                worst["Phat"] = max(worst["Phat"], np.max(np.abs(tPm - Pc @ Pp @ Pc.conj().T)))
                worst["Dov"] = max(worst["Dov"], np.max(np.abs(tDov - Pc @ Dov @ Pc.conj().T)))
                P0 = Pc_matrix(L, spin=G0)
                mut["gamma_0"] = min(mut["gamma_0"], np.max(np.abs(tDW - P0 @ DW @ P0.conj().T)))
                Pn = Pc_matrix(L, translate=False)
                mut["no translation"] = min(mut["no translation"], np.max(np.abs(tDW - Pn @ DW @ Pn.conj().T)))
        print(f"  L={L}: max residual D_W {worst['DW']:.1e}, H_T (sign -) {worst['HT']:.1e}, "
              f"Phat_-[thU] vs Pc Phat_+ Pc^dag {worst['Phat']:.1e}, D_ov {worst['Dov']:.1e}")
        print(f"        mutants (min residual over fields; must be O(1)): gamma_0 {mut['gamma_0']:.2e}, "
              f"theta without translation {mut['no translation']:.2e}")
    # theta = T_(1,0) o (R = diag(-1, 1) pullback) in Wren's conventions (so K4(4) applies to it)
    L = 4
    U = rand_field(rng, L, 1.0)
    R = np.array([[-1, 0], [0, 1]])
    comp = W["translate_field"](W["apply_O2Z_U"](U, R), (1, 0))
    eta = rng.normal(size=(2, L, L))
    compe = W["translate_1form"](W["apply_O2Z_1form"](eta, R), (1, 0))
    print(f"  theta == T_(1,0) o pullback by diag(-1,1): field {np.max(np.abs(comp - theta_U(U))):.1e}, "
          f"1-form {np.max(np.abs(compe - theta_eta(eta))):.1e}   [{time.time() - t0:.0f}s]")


# ------------------------------------------------------------------ T2
def T2(nf=2):
    print("T2  Lbar theta-odd and chi-odd at L = 4 (Wren's eval_L_diamond / eval_Lbar_diamond, n_gl_s=8, n_gl_k=6)")
    L = 4
    rng = np.random.default_rng(7)
    Psite = W["build_P_site"](L)
    for i in range(nf):
        U, th, AT, h = W["random_admissible_U"](rng, L, eps_th=0.035)
        eta = rng.normal(0.0, 1.0, size=(2, L, L))
        ts = time.time()
        Lb = W["eval_Lbar_diamond"](L, U, eta, Psite)
        tLb = W["eval_Lbar_diamond"](L, theta_U(U), theta_eta(eta), Psite)
        t_one = (time.time() - ts) / 2
        Ld, _ = W["eval_L_diamond"](L, U, eta, Psite)
        tLd, _ = W["eval_L_diamond"](L, theta_U(U), theta_eta(eta), Psite)
        # average without det R
        nodet = lambda UU, ee: sum(W["eval_L_diamond"](L, W["apply_O2Z_U"](UU, R), W["apply_O2Z_1form"](ee, R), Psite)[0]
                                  for R in W["O2Z"]) / 8.0
        Ln, tLn = nodet(U, eta), nodet(theta_U(U), theta_eta(eta))
        print(f"  field {i}: h=({h[0]:+.3f},{h[1]:+.3f})  Lbar={Lb:+.10e}  Lbar[thU,th eta]={tLb:+.10e}  "
              f"|sum|={abs(Lb + tLb):.2e}  (one Lbar {t_one:.0f}s)")
        print(f"           mutant unaveraged: L={Ld:+.6e} L[th]={tLd:+.6e} |sum|={abs(Ld + tLd):.2e};  "
              f"mutant no det R: |sum|={abs(Ln + tLn):.2e}, |diff|={abs(Ln - tLn):.2e}", flush=True)
    # chi-odd
    U, _, _, _ = W["random_admissible_U"](rng, L, eps_th=0.035)
    eta = rng.normal(0.0, 1.0, size=(2, L, L))
    Lb = W["eval_Lbar_diamond"](L, U, eta, Psite)
    W["SPECIES"] = [(q, -c) for q, c in W["SPECIES"]]
    Lbc = W["eval_Lbar_diamond"](L, U, eta, Psite)
    W["SPECIES"] = [(q, -c) for q, c in W["SPECIES"]]
    print(f"  chi-odd: Lbar^3450 = {Lb:+.10e}, Lbar^(chi flipped) = {Lbc:+.10e}, |sum| = {abs(Lb + Lbc):.2e}"
          f"   [{time.time() - t0:.0f}s]")


# ------------------------------------------------------------------ T3
def transported_frame(L, q, chi, A, N, base):
    """Polar (Lowdin) discrete parallel transport of the frame `base` of Phat_chi[1] along t -> e^{i t q A}, t in [0,1]."""
    v = base.copy()
    for k in range(1, N + 1):
        _, _, _, Pm, _, _ = ops(L, np.exp(1j * q * A * k / N))
        P = Pm if chi == 1 else np.eye(2 * L * L) - Pm
        v = P @ v
        g = v.conj().T @ v
        e, Q = np.linalg.eigh(g)
        v = v @ (Q @ np.diag(e ** -0.5) @ Q.conj().T)
    return v


def weyl_det(L, q, chi, U, v):
    _, _, _, _, Dov, _ = ops(L, U ** q)
    V = L * L
    u = np.zeros((2 * V, V), complex)
    for x in range(V):
        u[2 * x + (0 if chi == 1 else 1), x] = 1.0   # antifermion basis: P_+ (e_1) for left, P_- (e_2) for right
    return np.linalg.det(u.conj().T @ Dov @ v)


def base_frame(L, q, chi):
    _, _, _, Pm, _, _ = ops(L, np.ones((2, L, L), complex))
    P = Pm if chi == 1 else np.eye(2 * L * L) - Pm
    w, vecs = np.linalg.eigh(P)
    return vecs[:, w > 0.5]


def T3(Ls=(4, 6), N=(40, 80), nf=3):
    print("T3  rho_s(U) = Z^tr_s[theta U] / conj Z^tr_s[U], straight path from U = 1 and its theta image, against rho_s(1)")
    rng = np.random.default_rng(11)
    for L in Ls:
        frames = {(q, chi): base_frame(L, q, chi) for q, chi in SPECIES}
        one = np.ones((2, L, L), complex)
        rho1 = {}
        for q, chi in SPECIES:
            z = weyl_det(L, q, chi, one, frames[(q, chi)])
            rho1[(q, chi)] = z / np.conj(z)
        for i in range(nf):
            A = rng.uniform(-0.25, 0.25, size=(2, L, L))
            U = np.exp(1j * A)
            tA = np.angle(theta_U(U))
            assert np.allclose(np.exp(1j * tA), theta_U(U))
            line = f"  L={L} field {i}:"
            tot, tot_m = 1.0 + 0j, 1.0 + 0j
            for q, chi in SPECIES:
                vals = []
                for n in N:
                    vU = transported_frame(L, q, chi, A, n, frames[(q, chi)])
                    vT = transported_frame(L, q, chi, tA, n, frames[(q, chi)])
                    zU, zT = weyl_det(L, q, chi, U, vU), weyl_det(L, q, chi, theta_U(U), vT)
                    vals.append((zT / np.conj(zU), zT / zU, abs(zU)))
                r, rm, az = vals[-1]
                conv = abs(vals[-1][0] - vals[-2][0])
                line += (f" q{q}: |rho/rho(1) - 1| = {abs(r / rho1[(q, chi)] - 1):.1e} (N-change {conv:.0e}, |Z| {az:.2e}),"
                         f" mutant no-conj |.-1| = {abs(rm / rho1[(q, chi)] - 1):.1e};")
                tot *= r / rho1[(q, chi)]
                tot_m *= rm / rho1[(q, chi)]
            print(line + f"  product: |rho/rho(1) - 1| = {abs(tot - 1):.1e}, mutant {abs(tot_m - 1):.1e}", flush=True)
    print(f"  [{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    which = sys.argv[1:] or ["T1", "T3", "T2"]
    for t in which:
        {"T1": T1, "T2": T2, "T3": T3}[t]()
        print()
