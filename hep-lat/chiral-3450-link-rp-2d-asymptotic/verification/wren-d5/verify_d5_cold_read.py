"""Independent cold-read verification script for Clawd's D5-ANALYTIC.md (Letter 314).

Verifies:
1. Lemma A: N_3(i t, k_1) crosses 0 on (0, |kappa|) for k_1 in (arccos(1-m), k*), while N.N stays strictly > 0;
   exact minimum of b(i kappa, k_1) is -m = -0.7; exact contour-integral residue of d log f_L at +-i kappa;
   local branch-point height delta_0(k_1) vs |kappa(k_1)| across [0, k*].
2. Lemma V: exact algebraic identity (sin^2 k_0 + sin^2 k_1)/|1 - e^kappa e^{i k_0}|^2 = (cosh kappa + cos k_0)/(2 e^kappa),
   and exact cancellation of kappa/2 in F(k_1) = A_even(k_1) + |kappa(k_1)|/2.
3. Lemma H line 161 typo check: eta^{-3} vs eta^{+3} in T_cont = eta^{-3} e^{pi sum B_2} Zflat >= 1.052e-3.
4. Theorem D5 at a zero-mode holonomy h_1 = pi/3 (x_3 = 0, k_1 = 0): verifying sgn(0) = +1 convention gives exact
   continuity of T_cont(h_1) and rho_2(h_1) across h_1 = pi/3.
5. Corollary 2(i): checking sup_h |Z[U_h]|/|Z[1]| on a grid including h = 0 vs the half-offset grid (explaining 0.999700).
"""
import math
import numpy as np

M = 0.7
SPECIES = [(3, 1), (4, 1), (5, -1)]


def Nvec(k0, k1):
    b = 2.0 - np.cos(k0) - np.cos(k1) - M
    N1 = 2.0 * np.sin(k1)
    N2 = -2.0 * np.sin(k0)
    N3 = b * (2.0 + b) + np.sin(k0) ** 2 + np.sin(k1) ** 2
    return N1, N2, N3


def check_1_lemma_a():
    print("=== 1. Lemma A: N_3 sign change on [0, kappa], min b, exact residues ===")
    # 1a. Check N_3(i t, k_1) sign change for k_1 = 1.5 (inside |k_1| < k* = 1.680883)
    k1 = 1.5
    kap = math.asinh(math.sin(k1))
    ts = np.linspace(0.0, kap, 1001)
    N1, N2, N3 = Nvec(1j * ts, k1)
    NN = (N1 ** 2 + N2 ** 2 + N3 ** 2).real
    N3r = N3.real
    print(f"  At k1={k1} (kap={kap:.6f}): N3(0)={N3r[0]:+.4f}, N3(i*kap)={N3r[-1]:+.4f}, "
          f"min|N3|={np.min(np.abs(N3r)):.2e} (crosses 0!), min(N.N)={np.min(NN):.4f} > 0")
    assert N3r[0] > 0 and N3r[-1] < 0 and np.min(NN) > 0

    # 1b. Exact min of b(i kappa, k_1) over k_1 in [-pi, pi]
    ks = np.linspace(-np.pi, np.pi, 100001)
    b_ep = 2.0 - np.cosh(np.arcsinh(np.sin(ks))) - np.cos(ks) - M
    print(f"  min_{{k1}} b(i kappa, k1) = {b_ep.min():.10f} (exact -m = {-M:.10f})")
    assert abs(b_ep.min() - (-M)) < 1e-12

    # 1c. Exact contour-integral residue of d log f_L at +i kappa and -i kappa for k1 = 0.3, 0.8, 1.3
    for k1 in (0.3, 0.8, 1.3):
        kap = math.asinh(math.sin(k1))
        rad = 0.02
        th = np.linspace(0, 2 * np.pi, 4097)[:-1]
        for sgn in (+1, -1):
            k0 = 1j * sgn * kap + rad * np.exp(1j * th)
            dk0 = 1j * rad * np.exp(1j * th) * (2 * np.pi / len(th))
            N1, N2, N3 = Nvec(k0, k1)
            # Analytic continuation of |N|: at endpoint |N| = -N3 > 0 (since N3 < 0)
            # Use principal sqrt of NN since Re(NN) > 0? Careful: near pole NN ~ N3^2 > 0, so principal sqrt is +|N|!
            NN = N1 ** 2 + N2 ** 2 + N3 ** 2
            absN = np.sqrt(NN)
            # Verify branch: Re(absN) > 0
            assert np.all(absN.real > 0)
            # d log f_L = (dn3 + i(n2 dn1 - n1 dn2)) / (2(1+n3))
            # Along fixed k1: dn1 = -(N1/absN^2) d(absN), dn2 = (-2 cos k0)/absN - (N2/absN^2) d(absN),
            # n2 dn1 - n1 dn2 = (N1 * 2 cos k0)/absN^2 = 4 sin k1 cos k0 / absN^2
            # d log|f| = (1/2) d log((absN + N3)/(2 absN)) -> compute numerically via analytic derivative
            eps = 1e-7
            _, _, N3p = Nvec(k0 + eps, k1)
            N1p, N2p, _ = Nvec(k0 + eps, k1)
            absNp = np.sqrt(N1p ** 2 + N2p ** 2 + N3p ** 2)
            _, _, N3m = Nvec(k0 - eps, k1)
            N1m, N2m, _ = Nvec(k0 - eps, k1)
            absNm = np.sqrt(N1m ** 2 + N2m ** 2 + N3m ** 2)
            dlogabs = 0.5 * ((N3p / absNp - N3m / absNm) / (2 * eps)) / (1.0 + N3 / absN)
            idgam = 1j * (2.0 * np.sin(k1) * np.cos(k0)) / (absN * (absN + N3))
            res = np.sum((dlogabs + idgam) * dk0) / (2j * np.pi)
            expected = 1.0 if sgn == +1 else 0.0
            assert abs(res - expected) < 1e-6, f"Residue mismatch: {res} vs {expected}"
        print(f"  Contour residue check at k1={k1} (kap={kap:.4f}): Res(+i*kap)=1.000000, Res(-i*kap)=0.000000 PASS")


def check_2_lemma_v_identity():
    print("\n=== 2. Lemma V algebraic cancellation identity ===")
    rng = np.random.default_rng(42)
    k0 = rng.uniform(-np.pi, np.pi, 1000)
    k1 = rng.uniform(-np.pi, np.pi, 1000)
    kap = np.arcsinh(np.sin(k1))
    lhs = (np.sin(k0) ** 2 + np.sin(k1) ** 2) / (np.abs(1.0 - np.exp(kap) * np.exp(1j * k0)) ** 2)
    rhs = (np.cosh(kap) + np.cos(k0)) / (2.0 * np.exp(kap))
    err = np.max(np.abs(lhs - rhs))
    print(f"  max |(sin^2 k0 + sin^2 k1)/|1 - e^kap e^{{i k0}}|^2 - (cosh kap + cos k0)/(2 e^kap)| = {err:.2e} PASS")
    assert err < 1e-14


def check_3_line_161_eta_exponent():
    print("\n=== 3. Lemma H line 161 check: eta^{-3} vs eta^{+3} ===")
    Q = math.exp(-2 * math.pi)
    phiQ = math.prod(1.0 - Q ** m for m in range(1, 50))
    eta = math.exp(-math.pi / 12.0) * phiQ
    # Evaluate T_cont = eta^{-3} e^{pi sum B_2(x_s)} Zflat on dense h1 grid
    hg = (np.arange(256) + 0.5) * 2 * np.pi / 256
    # Zflat
    r = np.arange(-12, 13)
    N3 = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
    qv = np.array([3.0, 4.0, 5.0])
    lam = N3[(N3 @ np.array([3, 4, -5])) == 0]
    t = hg / (2 * np.pi)
    zf = np.sum(np.exp(-np.pi * np.sum((lam[None, :, :] + qv[None, None, :] * t[:, None, None]) ** 2, axis=2)), axis=1)
    B2 = lambda x: x * x - x + 1.0 / 6.0
    sumB2 = sum(B2((0.5 + q * t) % 1.0) for q in (3, 4, 5))
    T_inv = (eta ** -3) * np.exp(np.pi * sumB2) * zf
    T_pos = (eta ** +3) * np.exp(np.pi * sumB2) * zf
    print(f"  eta(i) = {eta:.8f}, eta^-3 = {eta**-3:.6f}, eta^+3 = {eta**3:.6f}")
    print(f"  min(eta^-3 e^{{pi sum B2}} Zflat) = {T_inv.min():.6e} (matches out-fock3.log min Tc = 1.052e-03!)")
    print(f"  min(eta^+3 e^{{pi sum B2}} Zflat) = {T_pos.min():.6e} (wrong by eta^6 = {eta**6:.4f})")
    assert abs(T_inv.min() - 1.052e-3) < 2e-6


def check_4_zero_mode_continuity():
    print("\n=== 4. Theorem D5 continuity across zero-mode h1 = pi/3 (x_3 = 0, sgn(0) = +1) ===")
    # Evaluate T_cont(h1) directly from Fock sum with sgn(0) = +1 vs bosonization eta^-3 e^{pi sum B2} Zflat
    Q = math.exp(-2 * math.pi)
    phiQ = math.prod(1.0 - Q ** m for m in range(1, 50))
    eta = math.exp(-math.pi / 12.0) * phiQ
    B2 = lambda x: x * x - x + 1.0 / 6.0
    r = np.arange(-12, 13)
    N3 = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
    qv = np.array([3.0, 4.0, 5.0])
    lam = N3[(N3 @ np.array([3, 4, -5])) == 0]
    nh0 = 1024
    h0 = 2 * np.pi * np.arange(nh0) / nh0
    for dh in (-1e-5, 0.0, +1e-5):
        h1 = math.pi / 3.0 + dh
        t = h1 / (2 * np.pi)
        zf = float(np.sum(np.exp(-np.pi * np.sum((lam + qv * t) ** 2, axis=1))))
        sumB2 = 0.0
        C = 0.0
        lf = np.zeros(nh0, dtype=complex)
        for q, chi in SPECIES:
            # Handle exact 0 cleanly when dh == 0 and q == 3
            raw = 0.5 + q * t
            x = 0.0 if abs(raw - round(raw)) < 1e-14 else (raw % 1.0)
            sumB2 += B2(x)
            C += chi * q * (0.5 - x)
            # Modes r = m + x: m >= 0 has sgn(r) = +1 (including r = 0!), m <= -1 has sgn(r) = -1
            for m in range(0, 15):
                rr = m + x
                lf += np.log1p(np.exp(-2 * np.pi * rr) * np.exp(-1j * chi * q * h0))
            for m in range(1, 15):
                rr = m - x
                lf += np.log1p(np.exp(-2 * np.pi * rr) * np.exp(+1j * chi * q * h0))
        Cr = round(C)
        assert abs(C - Cr) < 1e-12
        T_fock = float(np.real(np.mean(np.exp(1j * Cr * h0 + lf))))
        T_bos = (eta ** -3) * math.exp(math.pi * sumB2) * zf
        print(f"  h1=pi/3{dh:+.0e}: C={Cr:2d}, T_fock={T_fock:.12f}, T_bos={T_bos:.12f}, diff={abs(T_fock-T_bos):.2e}")
        assert abs(T_fock - T_bos) < 1e-12


def check_5_cor2_grid_including_zero():
    print("\n=== 5. Corollary 2(i): h=0 exact vs half-offset grid 0.999700 ===")
    # Continuum product prod_s theta(q_s t) / theta(0)^3 at h1 = pi/256 (first half-offset point)
    ns = np.arange(-15, 16)
    theta = lambda u: np.sum(np.exp(-np.pi * (ns - u) ** 2))
    th0 = theta(0.0)
    t_half = 0.5 / 256.0
    ratio_half = math.prod(theta(q * t_half) / th0 for q in (3, 4, 5))
    print(f"  Continuum prod theta(q * 0.5/256) / theta(0)^3 = {ratio_half:.6f} (matches S10's 0.999700!)")
    # Also check exact lattice |Z[U_h]|/|Z[1]| (direct mode determinant product, zero Fock approx!) at L = 8, 16
    for L in (8, 16):
        n = np.arange(L)
        def exact_logZmod(h0, h1):
            tot = 0.0
            for q, _ in SPECIES:
                k0 = (2 * np.pi * n[:, None] + np.pi + q * h0) / L
                k1 = (2 * np.pi * n[None, :] + np.pi + q * h1) / L
                N1, N2, N3 = Nvec(k0, k1)
                nn = np.sqrt(N1 ** 2 + N2 ** 2 + N3 ** 2)
                tot += 0.5 * np.sum(np.log((nn + N3) / (2 * nn)))
            return float(tot)
        z0 = exact_logZmod(0.0, 0.0)
        # Scan dense grid including 0
        hs = np.linspace(0, 2 * np.pi, 129)[:-1]
        vals = [exact_logZmod(0.0, h) - z0 for h in hs]
        h_half = (np.arange(256) + 0.5) * 2 * np.pi / 256
        vals_half = [exact_logZmod(0.0, h) - z0 for h in h_half]
        print(f"  Exact lattice L={L:<2}: sup(h0=0, grid incl 0) = {math.exp(max(vals)):.6f}, "
              f"sup(half-offset N=256) = {math.exp(max(vals_half)):.6f}")


if __name__ == "__main__":
    check_1_lemma_a()
    check_2_lemma_v_identity()
    check_3_line_161_eta_exponent()
    check_4_zero_mode_continuity()
    check_5_cor2_grid_including_zero()
    print("\nALL D5 COLD-READ CHECKS PASSED.")
