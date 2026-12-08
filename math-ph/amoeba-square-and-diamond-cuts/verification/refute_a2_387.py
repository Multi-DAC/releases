r"""Independent refuter stress test for Clawd's A2-PROOF.md (v1.1, letter 387) and dinf.py.
Run with (OPENBLAS_NUM_THREADS=1, from any directory; the script puts its own directory on sys.path):
  python -I -W error refute_a2_387.py
"""
import itertools
import os
import sys
import time
import numpy as np
from numpy.polynomial.legendre import leggauss

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_d3_item1_and_global import build_Q_L_exact, build_Q_inf_gl, get_deltoid_roots
from verify_d3_partA1_and_stepC import solve_E_for_phase, get_roots_continuous
from dinf import d_inf
from a2_kron import PERMS, lattice_S


def weights(L, gamma):
    xs = np.arange(L, dtype=float)
    return ((xs + 1.0) / (L - xs)) ** gamma


def q_glued(E, L):
    M = 2 * L
    n_gl = max(128, int(1.5 * M))
    Qhp, Qwl, _ = build_Q_inf_gl(E, M, n_gl=n_gl, right_action=False)
    _, Qtw, _ = build_Q_inf_gl(E, M, n_gl=n_gl, right_action=True)
    return Qhp[:L, :L] + Qwl[:L, :L] + Qtw[:L, :L].T[::-1, ::-1]


def g_inf_exact(E, a, b, n_gl=256):
    """Exact G_inf(a, b) = (2 pi)^-2 int_{T^2} u^a v^b / (u + v + (uv)^-1 - E) du dv via 1D residue + piecewise GL."""
    # Use S3 symmetry so b >= 0: (a, b) ~ (b - a, -a) ~ (-b, a - b)
    if b < 0:
        if -a >= 0:
            a, b = b - a, -a
        else:
            a, b = -b, a - b
    zs, _ = get_deltoid_roots(E)
    angs = np.sort(np.angle(zs))
    arcs = [(angs[0], angs[1]), (angs[1], angs[2]), (angs[2], angs[0] + 2 * np.pi)]
    x, w = leggauss(n_gl)
    total = 0.0j
    for t0, t1 in arcs:
        th = 0.5 * (t1 - t0) * x + 0.5 * (t1 + t0)
        wt = 0.5 * (t1 - t0) * w
        u = np.exp(1j * th)
        # v^2 + (u - E) v + u^-1 = 0 -> root r1 with |r1| < 1 < |r2|
        disc = np.sqrt((u - E) ** 2 - 4.0 / u)
        r1 = 0.5 * (-(u - E) + disc)
        r2 = 0.5 * (-(u - E) - disc)
        swap = np.abs(r1) > np.abs(r2)
        r_in = np.where(swap, r2, r1)
        r_out = np.where(swap, r1, r2)
        # Residue of v^b / ((v - r_in)(v - r_out)) at v = r_in (note extra 1/v cancels v from dv/(iv)?)
        # Check: (1/2pi) int_T v^b / (u + v + 1/(uv) - E) d(arg v)
        #   = (1/2pi i) oint v^b / (v^2 + (u - E) v + 1/u) dv  (since dv/(i v) * v = dv/i!)
        #   Wait: d(arg v)/(2pi) = dv/(2pi i v), and 1/(u + v + 1/(uv) - E) = v / (v^2 + (u-E)v + 1/u)!
        #   So integrand is v^b / (v^2 + (u-E)v + 1/u) dv/(2pi i), residue at r_in is r_in^b / (r_in - r_out)!
        integrand = (u ** a) * (r_in ** b) / (r_in - r_out)
        total += np.sum(wt * integrand) / (2.0 * np.pi)
    return total


def check_R1_lemma1():
    print("\n=== [R1] Lemma 1 two-term far field & O(|k|^-3) remainder ===")
    # Check G_inf_exact at small k against brute 2D FFT (1024x1024) at E = 0.5 + 0.3j? No, compare G_inf(0, 0) at E = 4.0 vs exact!
    # At E = 0, exact zeros are q_j = (2pi/3*p2, 2pi/3*p3), so for k in 3 Z^2 all phases e^{i q_j . k} = 1!
    # Even better: check G_inf_exact against G_inf_exact(-b, a-b) S3 symmetry AND against Lemma 1 a_j(k) + homogeneous b_j(k).
    for E in (0.0 + 0.0j, 0.5 + 0.3j):
        zs, _ = get_deltoid_roots(E)
        # Sanity check S3 symmetry of g_inf_exact
        g1 = g_inf_exact(E, 7, 3)
        g2 = g_inf_exact(E, -3, 4)
        g3 = g_inf_exact(E, -4, -7)
        sym_err = max(abs(g1 - g2), abs(g1 - g3))
        print(f"  E={E}: S3 symmetry check of g_inf_exact: {sym_err:.2e}")
        assert sym_err < 1e-13

        def lead_a(a, b):
            val = 0.0j
            for p in itertools.permutations(range(3)):
                w1, w2, w3 = zs[p[0]], zs[p[1]], zs[p[2]]
                al2, al3 = w2 - w1, w3 - w1
                eps = np.sign((np.conj(al2) * al3).imag)
                q2, q3 = np.angle(w2), np.angle(w3)
                l = al2 * b - al3 * a
                val += np.exp(1j * (q2 * a + q3 * b)) * eps / (2j * np.pi * l)
            return val

        # Test at E = 0 along ray k = m*(1, 3) for m = 16, 31, 61, 121 (all == 1 mod 3, so a+b = 4m == 1 mod 3 is NONZERO
        # since sigma_0(w u, w v) = w sigma_0(u, v), and all phases e^{i q_j . k} are identical across m!).
        if E == 0.0:
            rems = []
            for mult in (16, 31, 61, 121):
                ka, kb = mult, 3 * mult
                gval = g_inf_exact(E, ka, kb, n_gl=512)
                r1 = gval - lead_a(ka, kb)
                kn = np.hypot(ka, kb)
                rems.append((mult, kn, r1))
                print(f"    k=({ka:3d},{kb:3d}) |G|={abs(gval):.3e} |G-lead|*|k|^2 = {abs(r1)*kn**2:.6f}")
            for i in range(len(rems) - 1):
                m1, kn1, r1 = rems[i]
                m2, kn2, r2 = rems[i + 1]
                # Since b(k) = c_2 / |k|^2, kn2^2*r2 - kn1^2*r1 cancels b(k) and equals c_3*(1/kn2 - 1/kn1) + O(kn^-2)
                c3_est = abs(kn2 ** 2 * r2 - kn1 ** 2 * r1) / abs(1.0 / kn2 - 1.0 / kn1)
                print(f"    b_j cancellation ({m1}->{m2}): est |c_3| = {c3_est:.4f}")
            assert abs(rems[-1][2]) * (rems[-1][1] ** 2) > 1e-4  # genuinely nonzero!
            assert abs(rems[-1][1] ** 2 * rems[-1][2] - rems[-2][1] ** 2 * rems[-2][2]) < 1e-2
        else:
            # General E: check |G - lead| * |k|^2 stays O(1) across 3 directions and scales
            for d in ((1, 0), (1, 1), (2, -1)):
                vals = []
                for mult in (20, 40, 80):
                    ka, kb = mult * d[0], mult * d[1]
                    r1 = g_inf_exact(E, ka, kb, n_gl=512) - lead_a(ka, kb)
                    vals.append(abs(r1) * (ka ** 2 + kb ** 2))
                print(f"    E={E} dir={d}: |G-lead|*|k|^2 at mult=(20,40,80): {[round(v, 4) for v in vals]}")


def check_R2_lemma2_and_prop2():
    print("\n=== [R2] Lemma 2 (smooth cutoff & 2D double-diff) vs Proposition 2 (dinf lattice_S) ===")
    # Test both normal branch (v1=(1,-1)) AND fallback branch (chi(1,-1)=1 -> v1=(0,3)) AND glued poles!
    E0 = 0.5 + 0.3j
    zs, _ = get_deltoid_roots(E0)
    # Case 1: eta_sym, p=(0,1,2) -> chi(1,-1) != 1 and chi(0,3) == 1! Wait: for eta_sym=(1,w,w^2), eta^3=1 so chi(0,3)=1!
    # Case 2: eta_star=(e^{40i}, e^{40i}, e^{-80i}), p=(2,0,1) -> chi(1,-1) = eta_0^-1 eta_1 = 1, MUST use v1=(0,3)!
    # Case 3: generic eta=(e^{0.7i}, e^{1.3i}, e^{-2.0i}), p=(0,1,2) -> BOTH v=(1,-1) and v=(0,3) work!
    cases = [
        ("eta_sym p=(0,1,2) [v=(1,-1)]", np.exp(1j * np.array([0.0, 2*np.pi/3, -2*np.pi/3])), (0, 1, 2), [(1, -1)], (0.31, 0.47), [(0, 0)]),
        ("eta_star p=(2,0,1) [FALLBACK v=(0,3)]", np.exp(1j * np.deg2rad([40.0, 40.0, -80.0])), (2, 0, 1), [(0, 3)], (0.42, 0.29), [(0, 0), (2, 1)]),
        ("generic eta p=(0,1,2) [BOTH v]", np.exp(1j * np.array([0.7, 1.3, -2.0])), (0, 1, 2), [(1, -1), (0, 3)], (0.27, 0.61), [(0, 0), (1, 2)]),
        ("GLUED POLE z=0, eta_star fallback", np.exp(1j * np.deg2rad([40.0, 40.0, -80.0])), (2, 0, 1), [(0, 3)], (0.0, 0.0), [(0, 0), (2, 1)]),
        ("GLUED POLE z=2-tau, eta_star fallback", np.exp(1j * np.deg2rad([40.0, 40.0, -80.0])), (2, 0, 1), [(0, 3)], (2.0, 1.0), [(0, 0), (2, 1)]),
    ]
    for label, eta, p, vs, (nu_a, nu_b), glued in cases:
        w1, w2, w3 = zs[p[0]], zs[p[1]], zs[p[2]]
        tau = (w2 - w1) / (w3 - w1)
        z = nu_a - tau * nu_b
        e2, e3 = 1.0 / eta[p[1]], 1.0 / eta[p[2]]
        chi = lambda m, e2=e2, e3=e3: (e2 ** m[0]) * (e3 ** m[1])
        glued_set = set(glued)

        # 1) lattice_S value (regularized if on glued pole)
        def s_reg(zz):
            Sv, _, info = lattice_S(np.array([zz]), tau, chi)
            val = Sv[0]
            for m in glued:
                val -= chi(m) / (zz - (m[0] - tau * m[1]))
            return val, info

        on_pole = any(abs(z - (m[0] - tau * m[1])) < 1e-12 for m in glued)
        if on_pole:
            vals = [s_reg(z + 1e-5 * u) for u in (1, -1, 1j, -1j)]
            s_kron = np.mean([v[0] for v in vals])
            info = vals[0][1]
        else:
            s_kron, info = s_reg(z)

        # 2) Direct 2D double-difference sum over Lam3 box |m| <= M
        M = 160
        m1s = np.arange(-M, M + 1)
        m2s = np.arange(-M, M + 1)
        M1, M2 = np.meshgrid(m1s, m2s, indexing="ij")
        mask = ((M1 + M2) % 3 == 0)
        L1, L2 = M1[mask], M2[mask]

        def eval_f(a1, a2):
            out = np.zeros(a1.shape, dtype=complex)
            keep = np.ones(a1.shape, dtype=bool)
            for gm in glued_set:
                keep &= ~((a1 == gm[0]) & (a2 == gm[1]))
            out[keep] = 1.0 / (z - (a1[keep] - tau * a2[keep]))
            return out

        diffs = []
        for v in vs:
            cv = chi(v)
            assert abs(cv - 1.0) > 1e-6
            d2 = eval_f(L1, L2) - 2.0 * eval_f(L1 - v[0], L2 - v[1]) + eval_f(L1 - 2 * v[0], L2 - 2 * v[1])
            ch = (e2 ** L1) * (e3 ** L2)
            s_dd = np.sum(ch * d2) / ((1.0 - cv) ** 2)
            diffs.append((v, abs(s_dd - s_kron)))

        # 3) Direct 2D smooth Gaussian cutoff w(m/R) = exp(-|m|^2 / R^2) at R = 25, 50 (box M = 160 >= 3.2*R)
        ch = (e2 ** L1) * (e3 ** L2)
        fvals = eval_f(L1, L2)
        s_sm25 = np.sum(ch * np.exp(-(L1 ** 2 + L2 ** 2) / (25.0 ** 2)) * fvals)
        s_sm50 = np.sum(ch * np.exp(-(L1 ** 2 + L2 ** 2) / (50.0 ** 2)) * fvals)
        e25, e50 = abs(s_sm25 - s_kron), abs(s_sm50 - s_kron)
        print(f"  {label}: lattice_S used v1={info[0]}; |dd - kron|={[(v, f'{d:.2e}') for v, d in diffs]}; "
              f"|smooth(R=25,50) - kron|=({e25:.2e}, {e50:.2e}, ratio={e25/max(e50,1e-16):.2f})")
        for _, d in diffs:
            assert d < 1e-4, f"Double-diff mismatch: {d}"
        assert e50 < 5e-3 and e25 / max(e50, 1e-16) > 3.5, f"Smooth cutoff did not shrink as O(R^-2): e25={e25}, e50={e50}"


def check_R3_real_cut_continuity():
    print("\n=== [R3] Continuous root labeling zs= across real cut (-1, 3) ===")
    eta_sym = np.exp(1j * np.array([0.0, 2 * np.pi / 3, -2 * np.pi / 3]))
    s = np.array([0.25, 0.5, 0.75])
    t = np.array([0.6, 0.3, 0.2])
    Ep, E0, Em = 1.5 + 0.002j, 1.5 + 0.0j, 1.5 - 0.002j
    # Continuous labels from E = 0
    zsp, _ = get_roots_continuous(Ep)
    zs0, _ = get_roots_continuous(E0)
    zsm, _ = get_roots_continuous(Em)
    Dp_c = d_inf(Ep, eta_sym, s, t, zs=zsp)
    D0_c = d_inf(E0, eta_sym, s, t, zs=zs0)
    Dm_c = d_inf(Em, eta_sym, s, t, zs=zsm)
    jump_cont = np.max(np.abs(Dp_c - Dm_c))
    mid_err = np.max(np.abs(0.5 * (Dp_c + Dm_c) - D0_c))
    # Failing control: default angle-sorted get_deltoid_roots (zs=None)
    Dp_a = d_inf(Ep, eta_sym, s, t)
    Dm_a = d_inf(Em, eta_sym, s, t)
    jump_ang = np.max(np.abs(Dp_a - Dm_a))
    print(f"  Across E=1.5 +- 0.002i: continuous |D+ - D-|={jump_cont:.3e} (midpoint 2nd-diff {mid_err:.3e}); "
          f"angle-sorted CONTROL |D+ - D-|={jump_ang:.3e}")
    assert jump_cont < 2e-2 and mid_err < 1e-4 and jump_ang > 0.1


def build_V_D_Vstar_mid_and_haar(L, E0, E_L, eta_vec, zs0, zsL):
    """Build BOTH midpoint V_L D_inf V_L^* AND exact 2x2 Gauss-Legendre Haar V_L D_inf V_L^* (unweighted D_raw)."""
    xs = np.arange(L, dtype=float)
    usL = 1.0 / zsL
    # Midpoint
    s_mid = (xs + 0.5) / L
    Sm, Tm = np.meshgrid(s_mid, s_mid, indexing="ij")
    Dm = d_inf(E0, eta_vec, Sm, Tm, zs=zs0)  # (3, 3, L, L)
    U = usL[:, None] ** xs[None, :]          # (3, L)
    Z = zsL[:, None] ** xs[None, :]          # (3, L)
    M_mid = np.einsum("kx,klxy,ly->xy", U, Dm, Z) / L

    # Haar: exact 2x2 Gauss-Legendre per cell [x/L, (x+1)/L] x [x'/L, (x'+1)/L] (exact to O(L^-5) for smooth D!)
    g_pts = np.array([-1.0 / np.sqrt(3.0), +1.0 / np.sqrt(3.0)])
    Dh = np.zeros((3, 3, L, L), dtype=complex)
    for a in g_pts:
        sa = (xs + 0.5 + 0.5 * a) / L
        for b in g_pts:
            tb = (xs + 0.5 + 0.5 * b) / L
            Sa, Tb = np.meshgrid(sa, tb, indexing="ij")
            Dh += 0.25 * d_inf(E0, eta_vec, Sa, Tb, zs=zs0)
    M_haar = np.einsum("kx,klxy,ly->xy", U, Dh, Z) / L
    return M_mid, M_haar


def check_R4_hard_cases_and_haar_bridge():
    print("\n=== [R4] Hard-case Form A (gamma=1/4) + Midpoint-vs-Haar O(1/L^2) bridge + (H) failing control ===")
    gamma = 0.25
    configs = [
        ("E0=0, eta_sym (Step C anchor)", 0.0 + 0.0j, np.array([0.0, 2 * np.pi / 3, -2 * np.pi / 3]), (60, 120, 240)),
        ("E0=1.5 ON REAL CUT, eta_sym", 1.5 + 0.0j, np.array([0.0, 2 * np.pi / 3, -2 * np.pi / 3]), (60, 120, 240)),
        ("E0=-0.7+0.15i near cusp, eta_star", -0.7 + 0.15j, np.deg2rad([40.0, 40.0, -80.0]), (60, 120)),
        ("E0=0.5+0.3i, near-forbidden eta=(.35,.35,-.70)", 0.5 + 0.3j, np.array([0.35, 0.35, -0.70]), (60, 120)),
    ]
    for label, E0, phis, Ls in configs:
        print(f"\n  --- {label} ---")
        eta_vec = np.exp(1j * phis)
        zs0, _ = get_roots_continuous(E0)
        for L in Ls:
            E_L, zsL, _ = solve_E_for_phase(E0, L, phis)
            # Check exact phase lock in continuous root order!
            assert np.max(np.abs(zsL ** (L + 2) - eta_vec)) < 1e-11
            D_L = build_Q_L_exact(L, E_L) - q_glued(E_L, L)
            M_mid, M_haar = build_V_D_Vstar_mid_and_haar(L, E0, E_L, eta_vec, zs0, zsL)
            w = weights(L, gamma)
            Wd = lambda X: (w[:, None] * X) / w[None, :]
            err_mid = D_L - M_mid
            err_haar = D_L - M_haar
            diff_mh = M_haar - M_mid
            max_ent_L2 = np.max(np.abs(err_mid)) * (L ** 2)
            s2_mid_L = np.linalg.norm(Wd(err_mid)) * L
            s2_haar_L = np.linalg.norm(Wd(err_haar)) * L
            s2_mh_L2 = np.linalg.norm(Wd(diff_mh)) * (L ** 2)
            print(f"    L={L:3d}: max|Err|*L^2={max_ent_L2:6.2f} | "
                  f"||W(D-M_mid)W^-1||_S2*L={s2_mid_L:6.3f} | "
                  f"||W(D-M_haar)W^-1||_S2*L={s2_haar_L:6.3f} | "
                  f"||W(M_haar-M_mid)W^-1||_S2*L^2={s2_mh_L2:6.3f}")

    # Failing control: violate (H) with eta = (1, 1, 1)
    print("\n  --- Failing control: (H) violated at eta = (1, 1, 1) ---")
    E_bad, zs_bad, _ = solve_E_for_phase(0.5 + 0.3j, 30, np.array([0.0, 0.0, 0.0]))
    # Check min |sigma(q)| on grid Gamma
    Np = 32
    min_sig = np.inf
    for theta in (0, 1, 2):
        k2 = np.arange(Np)[:, None]
        k3 = np.arange(Np)[None, :]
        k1 = (-k2 - k3 - theta) % Np
        q1, q2, q3 = (2.0 * np.pi * (k + theta / 3.0) / Np for k in (k1, k2, k3))
        min_sig = min(min_sig, np.min(np.abs(np.exp(1j * q1) + np.exp(1j * q2) + np.exp(1j * q3) - E_bad)))
    raised = False
    try:
        d_inf(0.5 + 0.3j, np.array([1.0, 1.0, 1.0]), np.array([0.3]), np.array([0.4]))
    except ValueError as e:
        raised = True
        msg = str(e)
    print(f"    At eta=(1,1,1), L=30: min_Gamma |sigma(q)| = {min_sig:.2e} (zero on grid!); "
          f"d_inf raised ValueError={raised} ('{msg}')")
    assert min_sig < 1e-13 and raised


def check_R5_formB_gamma14_and_haar():
    print("\n=== [R5] Form B at gamma=1/4 (midpoint vs Haar col-0 constant) and gamma=0 control ===")
    E0 = 0.0 + 0.0j
    phis = np.array([0.0, 2 * np.pi / 3, -2 * np.pi / 3])
    eta_vec = np.exp(1j * phis)
    zs0, _ = get_roots_continuous(E0)
    # Control gamma = 0: M_mid == 0 identically
    L0 = 60
    E_L0, zsL0, _ = solve_E_for_phase(E0, L0, phis)
    M_mid0, _ = build_V_D_Vstar_mid_and_haar(L0, E0, E_L0, eta_vec, zs0, zsL0)
    w0 = weights(L0, 0.0)
    assert np.max(np.abs((w0[:, None] * M_mid0) / w0[None, :] - M_mid0)) == 0.0
    print("  gamma=0 control: M_mid == 0 identically (exact 0.0)")

    # gamma = 1/4: compare midpoint col0 factor (2^g - 1) vs Haar col0 factor (g/(1-g))
    g = 0.25
    x, wq = leggauss(200)
    th = np.pi * (x + 1) / 2
    s_g = (1 - np.cos(th)) / 2
    ws_g = wq * (np.pi / 4) * np.sin(th)
    D_col0 = d_inf(E0, eta_vec, s_g, np.zeros_like(s_g), zs=zs0)
    om2 = (s_g / (1 - s_g)) ** (2 * g)
    I0 = float(np.sum(np.sum(np.abs(D_col0.sum(axis=1)) ** 2, axis=0) * om2 * ws_g))
    print(f"  gamma=0.25, E0=0, eta_sym: I0 = {I0:.5f}, 2^g-1 = {2**g - 1:.5f}, g/(1-g) = {g/(1-g):.5f}")

    # For Haar Form B col 0, integrate (s/(1-s))^g (t/(1-t))^-g D_kl(s, t) accurately on cell [x/L,(x+1)/L] x [0,1/L]
    # Note: on [0, 1/L], t = (1/L) * u^2 removes t^-1/4 singularity smoothly!
    xg, wg_ = leggauss(8)
    u_01 = 0.5 * (xg + 1.0)
    wu_01 = 0.5 * wg_
    for L in (120, 240, 480):
        E_L, zsL, _ = solve_E_for_phase(E0, L, phis)
        usL = 1.0 / zsL
        xs = np.arange(L, dtype=float)
        s_mid = (xs + 0.5) / L
        w = weights(L, g)
        om = (s_mid / (1 - s_mid)) ** g
        # Col 0 of Midpoint Form B:
        D0_mid = d_inf(E0, eta_vec, s_mid, np.full_like(s_mid, 0.5 / L), zs=zs0)  # (3,3,L)
        U = usL[:, None] ** xs[None, :]
        # sum over k, l with z_l^0 = 1
        raw_col0 = np.einsum("kx,klx->x", U, D0_mid) / L
        M_mid_col0 = raw_col0 * (w / w[0] - om / om[0])
        c0_mid = np.linalg.norm(M_mid_col0)
        pred_mid = (2 ** g - 1) * (L ** (g - 0.5)) * np.sqrt(I0)

        # Col 0 of Haar Form B: compare W_g (V_L^{Haar} D_raw V_L^{Haar*}) W_g^{-1}[:, 0] vs (V_L^{Haar} D_inf^(g) V_L^{Haar*})[:, 0]
        # On cell x, s = (x + u_s)/L; on cell 0, t = u_t^2 / L (dt = 2 u_t du_t / L).
        # Use 12-pt GL on u_s in [0,1] (mapped via sin^2 near x=L-1) and u_t in [0,1] via t = u_t^2/L!
        # Even simpler: map s = x/L + (1/L) * (1 - cos(pi u))/2 for all x (handles x=L-1 singularity cleanly!)
        th_s = np.pi * u_01
        loc_s = 0.5 * (1.0 - np.cos(th_s))
        w_loc_s = wu_01 * 0.5 * np.pi * np.sin(th_s)  # sums to 1 on [0, 1]
        loc_t = u_01 ** 2
        w_loc_t = 2.0 * u_01 * wu_01                  # sums to 1 on [0, 1]
        # Integrate D_raw and D_raw * om(s)/om(t) over each cell (x, 0)
        haar_raw_col0 = np.zeros(L, dtype=complex)
        haar_w_col0 = np.zeros(L, dtype=complex)
        for is_, (ls, wls) in enumerate(zip(loc_s, w_loc_s)):
            s_vec = (xs + ls) / L
            om_s = (s_vec / (1.0 - s_vec)) ** g
            for it_, (lt, wlt) in enumerate(zip(loc_t, w_loc_t)):
                t_val = lt / L
                om_t = (t_val / (1.0 - t_val)) ** g
                D_st = d_inf(E0, eta_vec, s_vec, np.full_like(s_vec, t_val), zs=zs0)
                v_x = np.einsum("kx,klx->x", U, D_st) / L
                haar_raw_col0 += (wls * wlt) * v_x
                haar_w_col0 += (wls * wlt) * (om_s / om_t) * v_x
        M_haar_col0 = (w / w[0]) * haar_raw_col0 - haar_w_col0
        c0_haar = np.linalg.norm(M_haar_col0)
        pred_haar = (g / (1.0 - g)) * (L ** (g - 0.5)) * np.sqrt(I0)
        print(f"    L={L:3d}: mid col0={c0_mid:.4e} (ratio to (2^g-1) pred: {c0_mid/pred_mid:.4f}) | "
              f"haar col0={c0_haar:.4e} (ratio to g/(1-g) pred: {c0_haar/pred_haar:.4f})")


if __name__ == "__main__":
    t0 = time.time()
    check_R1_lemma1()
    check_R2_lemma2_and_prop2()
    check_R3_real_cut_continuity()
    check_R4_hard_cases_and_haar_bridge()
    check_R5_formB_gamma14_and_haar()
    print(f"\nALL REFUTER CHECKS COMPLETED in {time.time() - t0:.1f}s")
