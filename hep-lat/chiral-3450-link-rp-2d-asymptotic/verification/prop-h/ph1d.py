"""Prop H Day 1, T4-T7: the controls refute1 (REPORT.md F3-F6) found missing. Clawd, 2026-12-02.
T4 (F3): the eps_fd ladder on the AVERAGED Lbar (T2's field 1), not only on the unaveraged L-diamond (ph1c).
T5 (F4): a control that can see an AP sign. Under AP-AP: theta with a spurious sign tau (x0 = 0 flipped) must FAIL;
    R_0 alone (x0 -> -x0, field pulled back by diag(-1,1)) must fail as a pure permutation and pass with the sign tau.
    Under P-P (own builder) the R_0 pair must reverse. So the machinery detects a boundary sign when there is one.
T6 (F5): T2's identity with a wrong partner must FAIL: eta for theta eta; U for theta U; theta eta without the minus
    on eta_0.
T7 (F6): T3 on admissible fields (random_admissible_U, no gauge phases so the straight path from 1 stays admissible),
    with the H_T gap checked along both paths. Given T1 and the polar-step identity, T3 cannot fail: it is an
    implementation check of P1 + P3, nothing more.
Run: OPENBLAS_NUM_THREADS=1 python -B ph1d.py [T4 T5 T6 T7] > out-ph1d.log
"""
import sys
import time
import numpy as np
import ph1

W = ph1.W
G0, G1, I2 = W["G0"], W["G1"], W["I2"]
t0 = time.time()


def wilson_PP(L, U, m=0.7):
    """Own builder: D_W(-m)[U] with periodic boundary conditions in both directions (no seam signs)."""
    V = L * L
    D = np.zeros((V, 2, V, 2), dtype=complex)
    idx = np.arange(V)
    t, x = idx // L, idx % L
    D[idx, :, idx, :] += (2.0 - m) * I2
    for mu, G, j in ((0, G0, ((t + 1) % L) * L + x), (1, G1, t * L + ((x + 1) % L))):
        u = U[mu].ravel()
        D[idx, :, j, :] += (-0.5 * (I2 - G))[None] * u[:, None, None]
        D[j, :, idx, :] += (-0.5 * (I2 + G))[None] * np.conj(u)[:, None, None]
    return D.reshape(2 * V, 2 * V)


def site_map(L, f, spin, tau=None):
    """(P psi)(x) = tau(x0) spin psi(f(x)), f a map on sites (x0, x1) -> (y0, y1)."""
    V = L * L
    P = np.zeros((2 * V, 2 * V), complex)
    for x0 in range(L):
        for x1 in range(L):
            y0, y1 = f(x0, x1)
            s = 1.0 if tau is None else tau[x0]
            P[2 * (x0 * L + x1):2 * (x0 * L + x1) + 2, 2 * ((y0 % L) * L + y1 % L):2 * ((y0 % L) * L + y1 % L) + 2] = s * spin
    return P


def res(A, P, B):
    return np.max(np.abs(A - P @ B @ P.conj().T))


def T4():
    print("T4  eps_fd ladder on the averaged Lbar, T2's field 1 (L = 4, n_gl_s = 8, n_gl_k = 6)")
    fsrc = ph1.src[ph1.src.index("def eval_L_diamond("):ph1.src.index("def eval_Lbar_diamond(")]
    assert fsrc.count("eps_fd = 2e-5") == 1
    exec(compile(fsrc.replace("eps_fd = 2e-5", "eps_fd = EPS_FD"), "eval_L_diamond_eps", "exec"), W)
    L = 4
    rng = np.random.default_rng(7)
    Psite = W["build_P_site"](L)
    for i in range(2):
        U, th, AT, h = W["random_admissible_U"](rng, L, eps_th=0.035)
        eta = rng.normal(0.0, 1.0, size=(2, L, L))
    tU, teta = ph1.theta_U(U), ph1.theta_eta(eta)
    for eps in [8e-5, 4e-5, 2e-5, 1e-5, 5e-6]:
        W["EPS_FD"] = eps
        a = W["eval_Lbar_diamond"](L, U, eta, Psite)
        b = W["eval_Lbar_diamond"](L, tU, teta, Psite)
        print(f"  eps_fd = {eps:.0e}: Lbar = {a:+.12e}  |Lbar[U] + Lbar[thU]| = {abs(a + b):.3e}  [{time.time() - t0:.0f}s]",
              flush=True)
    W["EPS_FD"] = 2e-5


def T5():
    print("T5  can the machinery see a boundary sign? (L = 4 and 6, three fields each, max over fields)")
    rng = np.random.default_rng(5)
    R0 = np.array([[-1, 0], [0, 1]])
    for L in (4, 6):
        tau = np.ones(L)
        tau[0] = -1.0
        th = lambda x0, x1: (L - 1 - x0, x1)
        r0 = lambda x0, x1: (-x0, x1)
        out = {}
        for _ in range(3):
            U = ph1.rand_field(rng, L, 0.6)
            for bc, f in (("AP-AP", W["wilson_D"]), ("P-P", wilson_PP)):
                D, tD, rD = f(L, U), f(L, ph1.theta_U(U)), f(L, W["apply_O2Z_U"](U, R0))
                vals = {
                    "theta, no sign": res(tD, site_map(L, th, G1), D),
                    "theta, sign tau (mutant)": res(tD, site_map(L, th, G1, tau), D),
                    "R_0, no sign": res(rD, site_map(L, r0, G1), D),
                    "R_0, sign tau": res(rD, site_map(L, r0, G1, tau), D),
                }
                for k, v in vals.items():
                    out[(bc, k)] = max(out.get((bc, k), 0.0), v)
        for bc in ("AP-AP", "P-P"):
            print(f"  L={L} {bc}: " + ";  ".join(f"{k} {out[(bc, k)]:.2e}" for k in
                  ("theta, no sign", "theta, sign tau (mutant)", "R_0, no sign", "R_0, sign tau")))
    print("  expected: AP-AP theta 0 / mutant O(1), R_0 O(1) / 0;  P-P theta 0 / mutant O(1), R_0 0 / O(1)"
          f"   [{time.time() - t0:.0f}s]")


def T6():
    print("T6  T2's identity with a wrong partner must fail (T2's field 0, L = 4)")
    L = 4
    rng = np.random.default_rng(7)
    Psite = W["build_P_site"](L)
    U, th, AT, h = W["random_admissible_U"](rng, L, eps_th=0.035)
    eta = rng.normal(0.0, 1.0, size=(2, L, L))
    tU, teta = ph1.theta_U(U), ph1.theta_eta(eta)
    teta_nominus = teta.copy()
    teta_nominus[0] = -teta[0]
    Lb = W["eval_Lbar_diamond"](L, U, eta, Psite)
    rows = [("theta U, theta eta (the identity)", W["eval_Lbar_diamond"](L, tU, teta, Psite)),
            ("theta U, eta (control)", W["eval_Lbar_diamond"](L, tU, eta, Psite)),
            ("U, theta eta (control)", W["eval_Lbar_diamond"](L, U, teta, Psite)),
            ("theta U, theta eta without the minus on eta_0 (control)", W["eval_Lbar_diamond"](L, tU, teta_nominus, Psite))]
    print(f"  Lbar[U, eta] = {Lb:+.10e}")
    for name, v in rows:
        print(f"  {name}: Lbar = {v:+.10e}, |Lbar[U, eta] + this| = {abs(Lb + v):.2e}", flush=True)
    print(f"  [{time.time() - t0:.0f}s]")


def T7(Ls=(4, 6), N=(40, 80), nf=2):
    print("T7  T3 on admissible fields (|theta_p| <= 0.035, Q = 0, holonomy h random, no gauge phases), H_T gap along both paths")
    rng = np.random.default_rng(13)
    for L in Ls:
        frames = {(q, chi): ph1.base_frame(L, q, chi) for q, chi in ph1.SPECIES}
        one = np.ones((2, L, L), complex)
        rho1 = {}
        for q, chi in ph1.SPECIES:
            z = ph1.weyl_det(L, q, chi, one, frames[(q, chi)])
            rho1[(q, chi)] = z / np.conj(z)
        for i in range(nf):
            U, th, AT, h = W["random_admissible_U"](rng, L, eps_th=0.035, with_gauge=False)
            A = np.angle(U)
            assert np.allclose(np.exp(1j * A), U)
            tA = np.angle(ph1.theta_U(U))
            gap = 9.0
            for q, chi in ph1.SPECIES:
                for k in range(0, 41, 4):
                    for AA in (A, tA):
                        gap = min(gap, ph1.ops(L, np.exp(1j * q * AA * k / 40))[5])
            line = f"  L={L} field {i}: max|theta_p| {np.max(np.abs(th)):.3f}, h=({h[0]:+.2f},{h[1]:+.2f}), min gap {gap:.3f};"
            tot = 1.0 + 0j
            for q, chi in ph1.SPECIES:
                vals = []
                for n in N:
                    vU = ph1.transported_frame(L, q, chi, A, n, frames[(q, chi)])
                    vT = ph1.transported_frame(L, q, chi, tA, n, frames[(q, chi)])
                    zU, zT = ph1.weyl_det(L, q, chi, U, vU), ph1.weyl_det(L, q, chi, ph1.theta_U(U), vT)
                    vals.append(zT / np.conj(zU))
                line += f" q{q} |rho/rho(1) - 1| {abs(vals[-1] / rho1[(q, chi)] - 1):.1e};"
                tot *= vals[-1] / rho1[(q, chi)]
            print(line + f" product {abs(tot - 1):.1e}", flush=True)
    print(f"  [{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    which = sys.argv[1:] or ["T5", "T7", "T6", "T4"]
    for t in which:
        {"T4": T4, "T5": T5, "T6": T6, "T7": T7}[t]()
        print()
    print("DONE")
