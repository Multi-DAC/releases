"""Standalone verification script for Track A4 (v2):
Subsystem Spectral Pullbacks, Universal Deformed-Renyi Laws,
the M-Term Schatten Barrier at alpha = 1/3, Tight Hypercube Separations,
and Finite Hyperbolic Test Configurations.

Runs under `python -I -X utf8 verify_a4_exact.py` with exit code 0 iff all checks pass.
Uses exact linear algebra, 50-digit mpmath arithmetic, and explicit positive/negative controls.

Labels used in the output:
  [CHECK]    a computation that could fail if the paper's claim (or this script) were wrong;
  [IDENTITY] an algebraic identity or a closed form compared with itself: it cannot fail
             and is printed only as a consistency record, not as evidence;
  [CONTROL]  a negative control: a deliberately wrong input that must be rejected,
             showing that the corresponding CHECK can fail.
Not tested here: the LOCC steps of Theorem 2.3 beyond the simulated protocols of
Theorem 2.1, Lemma 2.2 and Lemma 3.1.
"""

import math
import random
from fractions import Fraction
import numpy as np
import mpmath as mp

mp.mp.dps = 50


def banner(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# =============================================================================
# 1. THEOREM 2.1: One-Party Orthogonal Direct-Sum Contraction (exact protocol)
# =============================================================================
def verify_theorem_2_1():
    banner("1. THEOREM 2.1: One-Party Orthogonal Direct-Sum Contraction")
    rng = np.random.default_rng(20261215)
    # 3 parties: party 0 has M=3 mutually orthogonal 2D subspaces (dim 6);
    # parties 1 and 2 have dim 3 with fully overlapping arbitrary entangled states!
    M = 3
    d0_block = 2
    d0 = M * d0_block
    d1, d2 = 3, 3

    psis = []
    for r in range(M):
        v = np.zeros((d0, d1, d2), dtype=np.complex128)
        block = rng.standard_normal((d0_block, d1, d2)) + 1j * rng.standard_normal((d0_block, d1, d2))
        v[r * d0_block : (r + 1) * d0_block, :, :] = block
        psis.append(v)

    psi_sum = sum(psis)
    norm_sq_direct = sum(float(np.vdot(v, v).real) for v in psis)
    norm_sq_sum = float(np.vdot(psi_sum, psi_sum).real)
    assert abs(norm_sq_direct - norm_sq_sum) < 1e-12

    # Build direct sum |Psi_in> = sum_r |psi_r> |r>_{F0} |r>_{F1} |r>_{F2}
    # Shape: (d0, d1, d2, M, M, M)
    psi_in = np.zeros((d0, d1, d2, M, M, M), dtype=np.complex128)
    for r in range(M):
        psi_in[:, :, :, r, r, r] = psis[r]

    # Fourier basis on F1, F2: |f_a> = (1/sqrt(M)) sum_r omega^{a r} |r>
    omega = np.exp(2j * np.pi / M)
    F_mat = np.array([[omega ** (a * r) / math.sqrt(M) for r in range(M)] for a in range(M)])
    assert np.linalg.norm(F_mat.conj().T @ F_mat - np.eye(M)) < 1e-14

    # Build party 0's controlled disentangling unitary U on H_0 x F_0:
    # U = sum_r Pi_r x X_r^dagger, where X_r^dagger |s> = |(s - r) mod M>
    U = np.zeros((d0 * M, d0 * M), dtype=np.complex128)
    for r in range(M):
        for b in range(d0_block):
            idx_h = r * d0_block + b
            for s in range(M):
                s_out = (s - r) % M
                U[idx_h * M + s_out, idx_h * M + s] = 1.0
    assert np.linalg.norm(U.conj().T @ U - np.eye(d0 * M)) < 1e-14

    max_err = 0.0
    total_prob = 0.0
    for a1 in range(M):
        for a2 in range(M):
            # Project F1 onto |f_{a1}> and F2 onto |f_{a2}>: <f_a|r> = conj(F_mat[a, r])
            bra1 = F_mat[a1, :].conj()
            bra2 = F_mat[a2, :].conj()
            # Post-measurement unnormalized state on (H0, H1, H2, F0)
            post = np.einsum("ijkabc,b,c->ijka", psi_in, bra1, bra2)
            prob = float(np.vdot(post, post).real) / norm_sq_direct
            total_prob += prob
            assert abs(prob - 1.0 / (M * M)) < 1e-13
            # Party 0 applies phase correction Z^{a1 + a2} on F0: |r> -> omega^{(a1+a2)r} |r>
            phases = np.array([omega ** ((a1 + a2) * r) for r in range(M)])
            post = post * phases[None, None, None, :]
            # Party 0 applies controlled unitary U on (H0, F0)
            post_flat = post.transpose(0, 3, 1, 2).reshape(d0 * M, d1 * d2)
            out_flat = U @ post_flat
            out = out_flat.reshape(d0, M, d1, d2).transpose(0, 2, 3, 1)
            # Check F0 is strictly decoupled in |0> and (H0,H1,H2) equals (1/M) * psi_sum!
            leakage = float(np.linalg.norm(out[:, :, :, 1:]))
            assert leakage < 1e-14
            err = float(np.linalg.norm(out[:, :, :, 0] * M - psi_sum))
            max_err = max(max_err, err)

    assert abs(total_prob - 1.0) < 1e-13
    assert max_err < 1e-13
    print(f"Verified exact 3-party (M={M}) deterministic LOCC protocol across all {M*M} branches:")
    print(f"  total_prob = {total_prob:.15f}, max state error = {max_err:.2e}, U unitary = OK")


# =============================================================================
# 2. LEMMA 2.2: Cyclic-Window Deterministic GHZ Reduction
# =============================================================================
def verify_lemma_2_2():
    banner("2. LEMMA 2.2: Cyclic-Window Deterministic GHZ Reduction")
    for D, Dp in [(5, 3), (7, 4), (6, 2)]:
        # Kraus operators on party 0: K_r = (1/sqrt(D')) sum_{j=0}^{D'-1} |j><(r+j) mod D|
        Ks = []
        comp = np.zeros((D, D), dtype=np.complex128)
        for r in range(D):
            K = np.zeros((Dp, D), dtype=np.complex128)
            for j in range(Dp):
                K[j, (r + j) % D] = 1.0 / math.sqrt(Dp)
            Ks.append(K)
            comp += K.conj().T @ K
        assert np.linalg.norm(comp - np.eye(D)) < 1e-14

        # Apply to 3-party |GHZ_3(D)>
        ghz_in = np.zeros((D, D, D), dtype=np.complex128)
        for x in range(D):
            ghz_in[x, x, x] = 1.0 / math.sqrt(D)
        ghz_target = np.zeros((Dp, Dp, Dp), dtype=np.complex128)
        for j in range(Dp):
            ghz_target[j, j, j] = 1.0 / math.sqrt(Dp)

        max_err = 0.0
        for r in range(D):
            post = np.einsum("ij,jkl->ikl", Ks[r], ghz_in)  # shape (Dp, D, D)
            prob = float(np.vdot(post, post).real)
            assert abs(prob - 1.0 / D) < 1e-14
            # Parties 1 and 2 apply cyclic shift S_r^dagger: |(r+j) mod D> -> |j>
            S = np.zeros((Dp, D), dtype=np.complex128)
            for j in range(Dp):
                S[j, (r + j) % D] = 1.0
            out = np.einsum("mj,nk,ijk->imn", S, S, post)
            err = float(np.linalg.norm(out * math.sqrt(D) - ghz_target))
            max_err = max(max_err, err)
        assert max_err < 1e-14
        print(f"  |GHZ_3({D})> -> |GHZ_3({Dp})>: Kraus completeness & all {D} branches exact (err={max_err:.2e})")


# =============================================================================
# 3. THEOREM 2.3 & COROLLARY 2.4: Deformed-Renyi Law vs Bugar-Vrana Infimum
# =============================================================================
def verify_theorem_2_3_and_cor_2_4():
    banner("3. THEOREM 2.3 & COROLLARY 2.4: Pullback & Deformed-Renyi Law")

    # 3a. [CHECK] Corollary 2.4 against an independent quantity (from lane a4pull, check C3).
    # For Vrana's singleton-bipartition spectral points, Bugar-Vrana eq. (upperEqProofMiddlestep)
    # gives on a diagonal GHZ-type state with spectrum p the exponent
    #     log2 h = max_q [ (1-alpha) * w * H(q) - alpha * D(q||p) ],   w = total singleton weight,
    # which is maximised NUMERICALLY here (coordinate search over the simplex, 50 digits) and compared
    # with Corollary 2.4's closed form gamma * log2(sum_i p_i^beta*). FAILS if they differ by > 1e-9.
    def H2(q):
        return -sum(x * mp.log(x, 2) for x in q if x > 0)

    def D2(q, p):
        return sum(x * mp.log(x / y, 2) for x, y in zip(q, p) if x > 0)

    rnd = random.Random(1215)
    worst = mp.mpf(0)
    for trial in range(12):
        R = rnd.randint(2, 5)
        p = [mp.mpf(rnd.random()) + mp.mpf("0.01") for _ in range(R)]
        S = sum(p)
        p = [x / S for x in p]
        a = mp.mpf(rnd.choice(["0.1", "0.25", "0.5", "0.7", "0.9"]))
        w = mp.mpf(rnd.choice(["0.15", "0.4", "0.6", "1"]))
        g = a + (1 - a) * w
        b = a / g
        closed = g * mp.log(sum(x ** b for x in p), 2)

        def obj(z):
            e = [mp.e ** zi for zi in z]
            s_ = sum(e)
            q = [x / s_ for x in e]
            return (1 - a) * w * H2(q) - a * D2(q, p)

        z = [mp.mpf(0)] * R
        step = mp.mpf(1)
        best = obj(z)
        while step > mp.mpf("1e-14"):
            improved = False
            for i in range(R):
                for sgn in (1, -1):
                    z2 = list(z)
                    z2[i] += sgn * step
                    v = obj(z2)
                    if v > best:
                        best, z, improved = v, z2, True
            if not improved:
                step /= 2
        rel = abs(best - closed) / max(abs(closed), mp.mpf(1))
        worst = max(worst, rel)
    assert worst < mp.mpf("1e-9"), f"C3 failed: worst rel diff {worst}"
    print(f"  [CHECK] Cor 2.4 vs Bugar-Vrana (upperEqProofMiddlestep) max_q optimisation, 12 random cases: "
          f"worst rel diff = {mp.nstr(worst, 3)} (< 1e-9)")
    # [CONTROL] the same comparison with order alpha in place of beta* must fail.
    p = [mp.mpf("0.7"), mp.mpf("0.2"), mp.mpf("0.1")]
    a = mp.mpf("0.5")
    w = mp.mpf("0.5")
    g = a + (1 - a) * w
    wrong = g * mp.log(sum(x ** a for x in p), 2)
    right = g * mp.log(sum(x ** (a / g) for x in p), 2)
    opt = max((1 - a) * w * H2(q) - a * D2(q, p)
              for q in ([x ** (a / g) / sum(y ** (a / g) for y in p) for x in p],))
    assert abs(opt - right) < mp.mpf("1e-40") and abs(wrong - right) > mp.mpf("1e-3")
    print(f"  [CONTROL] order alpha in place of beta*: {mp.nstr(wrong, 10)} vs {mp.nstr(right, 10)} "
          f"(differs by {mp.nstr(abs(wrong - right), 3)}: the C3 comparison can fail)")

    # 3b. [CHECK] Type-class sandwich in the proof of Theorem 2.3(i) (from lane a4pull, check C4):
    # every type term N_m^gamma prod a_r^{m_r} <= S^{gamma n}, and (sum over types)^{1/n} lies within
    # the (n+1)^{M/n} band around S^gamma. FAILS if a term exceeds S^{gamma n} or the band is missed.
    a_vals = [mp.mpf("0.3"), mp.mpf("1.7"), mp.mpf("0.9")]
    gam = mp.mpf("0.62")
    Mt = 3
    S = sum(x ** (1 / gam) for x in a_vals)
    viol = 0
    for n in [1, 2, 5, 13, 40, 120]:
        tot = mp.mpf(0)
        for m1 in range(n + 1):
            for m2 in range(n + 1 - m1):
                m3 = n - m1 - m2
                N = mp.factorial(n) / (mp.factorial(m1) * mp.factorial(m2) * mp.factorial(m3))
                t = N ** gam * a_vals[0] ** m1 * a_vals[1] ** m2 * a_vals[2] ** m3
                tot += t
                if t > S ** (gam * n) * (1 + mp.mpf("1e-30")):
                    viol += 1
        hi = tot ** (mp.mpf(1) / n)
    assert viol == 0
    assert S ** gam * mp.power(121, -mp.mpf(Mt) / 120) <= hi <= S ** gam * mp.power(121, mp.mpf(Mt) / 120)
    print(f"  [CHECK] type-class sandwich: 0 terms above S^(gamma n); n=120 root {mp.nstr(hi, 10)} "
          f"vs S^gamma = {mp.nstr(S ** gam, 10)}")

    cases = [
        (0.5, 0.5, [0.7, 0.2, 0.1]),
        (0.6, 0.3, [0.5, 0.3, 0.15, 0.05]),
        (0.75, 0.4, [0.8, 0.2]),
        (0.25, 0.5, [0.6, 0.3, 0.1]),
        (0.5, 0.2, [0.45, 0.35, 0.12, 0.05, 0.03]),
        (0.8, 0.75, [0.9, 0.07, 0.03]),
    ]
    for alpha, d_uv, p_list in cases:
        p = np.array(p_list, dtype=float)
        assert abs(np.sum(p) - 1.0) < 1e-15
        gamma = alpha + (1.0 - alpha) * d_uv
        beta_star = alpha / gamma
        # [IDENTITY] Mobius inverse-order identity in 50-digit mpmath (algebra; cannot fail):
        a_mp = mp.mpf(str(alpha))
        c_mp = mp.mpf(str(d_uv))
        g_mp = a_mp + (1 - a_mp) * c_mp
        b_mp = a_mp / g_mp
        lhs_mob = (1 / b_mp) - 1
        rhs_mob = c_mp * ((1 / a_mp) - 1)
        assert abs(lhs_mob - rhs_mob) < mp.mpf("1e-48")
        assert abs(g_mp * (1 - b_mp) - (1 - a_mp) * c_mp) < mp.mpf("1e-48")

        theory = (np.sum(p ** beta_star)) ** gamma
        # [IDENTITY] Renyi-entropy form log2(h)/(1-alpha) == d_uv * H_{beta_*}(p) (Mobius algebra; cannot fail)
        H_beta = math.log2(np.sum(p ** beta_star)) / (1.0 - beta_star)
        H_alpha = math.log2(np.sum(p ** alpha)) / (1.0 - alpha)
        assert abs(math.log2(theory) / (1.0 - alpha) - d_uv * H_beta) < 1e-13
        # [CHECK] strict tightening H_{beta*} < H_alpha for non-flat p and d_uv < 1 (fails if beta* <= alpha)
        assert H_beta < H_alpha
        print(f"  alpha={alpha:.2f}, d={d_uv:.2f}, beta*={beta_star:.6f}: "
              f"h={theory:.12f}, H_beta*={H_beta:.6f} < H_alpha={H_alpha:.6f}")

    # [IDENTITY] l_{1/gamma} direct-sum law on bipartite states, evaluated from the closed form on both
    # sides (the closed form compared with itself; cannot fail). The strict subadditivity h_dsum < h1+h2
    # is subadditivity of x^gamma.
    # |sigma_1> (+) _{uv} |sigma_2> = sqrt(q) |sigma_1> (+) sqrt(1-q) |sigma_2>
    alpha, d_uv = 0.5, 0.5
    gamma = alpha + (1.0 - alpha) * d_uv  # 0.75
    beta_star = alpha / gamma  # 2/3
    p1 = np.array([0.7, 0.3]) * 0.4
    p2 = np.array([0.5, 0.3, 0.2]) * 0.6
    h1 = (np.sum(p1 ** beta_star)) ** gamma
    h2 = (np.sum(p2 ** beta_star)) ** gamma
    h_dsum = (np.sum(np.concatenate([p1, p2]) ** beta_star)) ** gamma
    h_law = (h1 ** (1.0 / gamma) + h2 ** (1.0 / gamma)) ** gamma
    assert abs(h_dsum - h_law) < 1e-15
    assert h_dsum < h1 + h2  # strictly subadditive on 2-party direct sum!
    print(f"  [IDENTITY] l_{{1/gamma}} direct-sum law from the closed form (gamma={gamma}): "
          f"h(dsum)={h_dsum:.12f} == law={h_law:.12f} < h1+h2={h1+h2:.12f}")


# =============================================================================
# 4. LEMMA 3.1, COROLLARY 3.2 & THEOREM 3.3: Teleportation & M-Term Barrier
# =============================================================================
def verify_section_3():
    banner("4. LEMMA 3.1 & THEOREM 3.3: Non-Flat Teleportation & M-Term Barrier")
    rng = np.random.default_rng(777)

    # 4a. Exact simulation of 2-step entanglement-spectrum teleportation (Lemma 3.1)
    dX, dY = 2, 3
    D = dX * dY
    psi_raw = rng.standard_normal((dX, dY, dX, dY)) + 1j * rng.standard_normal((dX, dY, dX, dY))
    psi_hat = psi_raw / np.linalg.norm(psi_raw)

    # Schmidt decomposition across AB | CD
    M_mat = psi_hat.reshape(D, D)
    U_s, svals, Vh_s = np.linalg.svd(M_mat, full_matrices=False)
    R_plus = len(svals)
    # Local isometries: U_B: |r> -> |u_r>_{A'B'}, V_C: |r> -> |v_r>_{C'D'}
    # Applied to |sigma_+>_{BC} = sum_r svals[r] |r>_B |r>_C yields
    # |chi>_{A'B'C'D'} = sum_r svals[r] |u_r>_{A'B'} |v_r>_{C'D'} (exact copy of psi_hat held at B, C!)
    chi = np.einsum("ir,r,rj->ij", U_s, svals, Vh_s).reshape(dX, dY, dX, dY)
    assert np.linalg.norm(chi - psi_hat) < 1e-14

    # Generalized Heisenberg-Weyl operators W_{x,z} = X^x Z^z
    def hw_op(d, x, z):
        w = np.exp(2j * np.pi / d)
        X = np.roll(np.eye(d, dtype=np.complex128), 1, axis=0)
        Z = np.diag([w ** k for k in range(d)])
        return np.linalg.matrix_power(X, x) @ np.linalg.matrix_power(Z, z)

    # Bell basis |Phi_{x,z}> = (W_{x,z} x I) |e(d)>
    # Teleport A' -> A via |e_{AB}(dX)> and D' -> D via |e_{CD}(dY)>:
    # For outcome (xA, zA) on (A', B1) and (xD, zD) on (D', C3):
    # <Phi_{x,z}| (|a'> |b1>) = (1/sqrt(d)) sum_k conj((W_{x,z})_{a', k}) delta_{b1, k}
    # After A applies W_{xA, zA} to A1 and D applies W_{xD, zD} to D3, state on (A1, B', C', D3) must equal psi_hat!
    e_X = np.eye(dX, dtype=np.complex128) / math.sqrt(dX)
    e_Y = np.eye(dY, dtype=np.complex128) / math.sqrt(dY)
    max_tel_err = 0.0
    total_tel_prob = 0.0
    for xA in range(dX):
        for zA in range(dX):
            WA = hw_op(dX, xA, zA)
            # Bell bra on (A', B1): B_A[a', b1] = conj(WA[a', b1]) / sqrt(dX)
            # Contracting with |e_{A1 B1}> (delta_{a1, b1}/sqrt(dX)) gives map a' -> a1:
            # M_A[a1, a'] = conj(WA[a', a1]) / dX = (WA^dagger)[a1, a'] / dX!
            # Wait: check exact Bell measurement convention:
            # |Phi_{x,z}> = (W_{x,z} x I) |e(d)> = (1/sqrt(d)) sum_k (W_{x,z}|k>)_{A'} |k>_{B1}
            # So <Phi_{x,z}|_{A'B1} |e(d)>_{A1 B1} = (1/d) sum_k |k>_{A1} <k|_{A'} W_{x,z}^dagger = (1/d) W_{x,z}^dagger!
            # Thus A applies W_{x,z} to A1 to get W_{x,z} W_{x,z}^dagger = I!
            MA = np.einsum("ab,cb->ac", e_X, WA.conj() / math.sqrt(dX))  # (A1, A')
            for xD in range(dY):
                for zD in range(dY):
                    WD = hw_op(dY, xD, zD)
                    MD = np.einsum("ab,cb->ac", e_Y, WD.conj() / math.sqrt(dY))  # (D3, D')
                    post = np.einsum("pa,abcd,qd->pbcq", MA, chi, MD)
                    prob = float(np.vdot(post, post).real)
                    total_tel_prob += prob
                    assert abs(prob - 1.0 / (dX * dX * dY * dY)) < 1e-14
                    corrected = np.einsum("ia,abcd,ld->ibcl", WA, post, WD) * (dX * dY)
                    err = float(np.linalg.norm(corrected - psi_hat))
                    max_tel_err = max(max_tel_err, err)
    assert abs(total_tel_prob - 1.0) < 1e-13
    assert max_tel_err < 1e-14
    print(f"  Exact 2-step non-flat teleportation ({dX}x{dY}x{dX}x{dY}): "
          f"all {dX*dX*dY*dY} Bell outcomes exact (max err={max_tel_err:.2e})")

    # 4b. Universal M-Term Schatten-2beta_* Barrier (Theorem 3.3) + Control below alpha = s/(1+s)
    def eval_schatten_barrier_sum(alpha, s, dX, dY, terms, cuts):
        """Return sum_{j=1}^M (B_j / h(|Phi>))^{1/(1+alpha)} for |Phi> = sum_j |T_j>."""
        D = dX * dY
        beta_star = alpha / (alpha + (1.0 - alpha) * s)
        p = 2.0 * beta_star
        total = 0.0
        for T, cut in zip(terms, cuts):
            if cut == "AB|CD":
                mat = T.reshape(D, D)
            else:
                mat = T.transpose(0, 3, 1, 2).reshape(D, D)
            sv = np.linalg.svd(mat, compute_uv=False)
            sv = sv[sv > 1e-15]
            norm_Sp = (np.sum(sv ** p)) ** (1.0 / p)
            # B_j / h(|Phi>) = D^{-(1-alpha)s} * norm_Sp^{2*alpha}
            ratio = (D ** (-(1.0 - alpha) * s)) * (norm_Sp ** (2.0 * alpha))
            total += ratio ** (1.0 / (1.0 + alpha))
        return total

    # Build |Phi(dX, dY)> = |e_{AC}(dX)> |e_{BD}(dY)>
    dX, dY = 4, 4
    D = dX * dY
    Phi = np.zeros((dX, dY, dX, dY), dtype=np.complex128)
    for i in range(dX):
        for j in range(dY):
            Phi[i, j, i, j] = 1.0 / math.sqrt(D)

    # Test random M-term decompositions (M=2, 3, 5, 7) across s in {0.25, 0.5} for alpha >= s/(1+s)
    for s in [0.5, 0.25]:
        a_thresh = s / (1.0 + s)
        min_observed = float("inf")
        for M in [2, 3, 5, 7]:
            for trial in range(5):
                Ts = [rng.standard_normal((dX, dY, dX, dY)) for _ in range(M - 1)]
                Ts.append(Phi - sum(Ts))
                cuts = ["AB|CD" if (j % 2 == 0) else "AD|BC" for j in range(M)]
                for alpha in [a_thresh, a_thresh + 0.05, 0.5, 0.75]:
                    val = eval_schatten_barrier_sum(alpha, s, dX, dY, Ts, cuts)
                    assert val >= 1.0 - 1e-12, f"Barrier violated! s={s}, alpha={alpha}, val={val}"
                    min_observed = min(min_observed, val)
        print(f"  [ILLUSTRATION] random decompositions, s={s:.2f} (threshold alpha={a_thresh:.4f}): "
              f"all M in {{2,3,5,7}} satisfy sum >= 1 (min={min_observed:.6f}; random draws sit far from the bound "
              f"and do not test its tightness; the SWAP-sum checks below do)")

    # Values of the barrier sum on two explicit decompositions at alpha = s/(1+s) (p = 1).
    for s in [0.5, 0.25]:
        a_thresh = s / (1.0 + s)
        # Split Phi into M=4 equal orthogonal diagonal pieces across AB|CD
        Ts_sat = []
        for b in range(4):
            Tb = np.zeros((dX, dY, dX, dY), dtype=np.complex128)
            for j in range(dY):
                Tb[b, j, b, j] = 1.0 / math.sqrt(D)
            Ts_sat.append(Tb)
        # a_j = 1/4 for each piece, so the M=4 sum is 4 * (1/4)^{2a/(1+a)} > 1.
        # The trivial decomposition M=1 (T_1 = Phi) gives exactly 1 at EVERY alpha, not only at s/(1+s),
        # so ">= 1" is tight everywhere and this value is not evidence for the location of the threshold.
        val_m1 = eval_schatten_barrier_sum(a_thresh, s, dX, dY, [Phi], ["AB|CD"])
        assert abs(val_m1 - 1.0) < 1e-13
        val_m4 = eval_schatten_barrier_sum(a_thresh, s, dX, dY, Ts_sat, ["AB|CD"] * 4)
        expected_m4 = 4.0 * (0.25 ** (2.0 * a_thresh / (1.0 + a_thresh)))
        assert abs(val_m4 - expected_m4) < 1e-13
        assert val_m4 > 1.0

    # 4c. Location of the threshold (replaces v1's d=10, alpha=0.10 control, which passed for any claimed
    # threshold in [0.1594, 1/3]). From lane a4bar (check_thm33 E1, F1), with Psi_+ = Phi - U2 on AB|CD
    # (C(d,2) singular values 2/d) and the SWAP term U2 on AD|BC (one singular value 1).
    def swap_sum_closed(alpha, s, d):
        alpha = mp.mpf(alpha)
        s = mp.mpf(s)
        d = mp.mpf(d)
        pp = 2 * alpha / (alpha + (1 - alpha) * s)
        R = d * (d - 1) / 2
        nrm = (R * (2 / d) ** pp) ** (1 / pp)
        DD = d * d
        r1 = DD ** (-(1 - alpha) * s) * nrm ** (2 * alpha)
        r2 = DD ** (-(1 - alpha) * s)
        return r1 ** (1 / (1 + alpha)) + r2 ** (1 / (1 + alpha))

    def swap_terms(d):
        Phi_d = np.zeros((d, d, d, d), dtype=np.float64)
        U2_d = np.zeros((d, d, d, d), dtype=np.float64)
        for i in range(d):
            for j in range(d):
                Phi_d[i, j, i, j] = 1.0 / d
                U2_d[i, j, j, i] = 1.0 / d
        return Phi_d - U2_d, U2_d

    # [CHECK] closed form == singular-value evaluation (eval_schatten_barrier_sum) for d = 2..8
    worst = 0.0
    for d in range(2, 9):
        Pp, U2 = swap_terms(d)
        for al in [0.05, 0.2, 1.0 / 3.0, 0.6]:
            for s in [0.5, 0.25]:
                num = eval_schatten_barrier_sum(al, s, d, d, [Pp, U2], ["AB|CD", "AD|BC"])
                worst = max(worst, abs(num - float(swap_sum_closed(al, s, d))))
    assert worst < 1e-10
    print(f"  [CHECK] SWAP-sum closed form vs SVD evaluation, d=2..8: max diff = {worst:.1e}")

    def alpha_flip(s, d):
        """alpha at which the 2-term SWAP sum crosses 1 (bisection on [1e-6, s/(1+s)])."""
        lo, hi = mp.mpf("1e-6"), mp.mpf(s) / (1 + mp.mpf(s))
        f = lambda al: swap_sum_closed(al, s, d) - 1
        assert f(lo) < 0 and f(hi) >= 0
        for _ in range(120):
            mid = (lo + hi) / 2
            if f(mid) < 0:
                lo = mid
            else:
                hi = mid
        return hi

    f10 = alpha_flip(0.5, 10)
    f1e8 = alpha_flip(0.5, 10 ** 8)
    assert abs(f10 - mp.mpf("0.159384")) < mp.mpf("5e-6")
    assert mp.mpf("0.3332") < f1e8 < mp.mpf("0.33325")
    print(f"  [CHECK] SWAP sum (s=1/2) crosses 1 at alpha = {mp.nstr(f10, 7)} for d=10 and "
          f"alpha = {mp.nstr(f1e8, 7)} for d=1e8 (so d=10 cannot locate the threshold 1/3)")

    # [CHECK] the pair alpha = 1/3 -+ 1e-3 at d = 1e8: below 1 just under 1/3, >= 1 just over 1/3.
    eps = mp.mpf("1e-3")
    third = mp.mpf(1) / 3
    v_lo = swap_sum_closed(third - eps, 0.5, 10 ** 8)
    v_hi = swap_sum_closed(third + eps, 0.5, 10 ** 8)
    assert v_lo < 1 and v_hi >= 1
    print(f"  [CHECK] d=1e8, s=1/2: SWAP sum at 1/3-1e-3 = {mp.nstr(v_lo, 12)} < 1; "
          f"at 1/3+1e-3 = {mp.nstr(v_hi, 12)} >= 1")

    # [CHECK]+[CONTROL] a4bar's discriminating control: a candidate threshold t is accepted iff the SWAP sum
    # is >= 1 at t + 0.004 for all d up to 1e100 and < 1 at t - 0.004 for some d. It must accept 1/3 and
    # reject 0.30, 0.25 and 0.36.
    def threshold_control(t, s=0.5, e=mp.mpf("0.004")):
        t = mp.mpf(t)
        hi_ok = all(swap_sum_closed(t + e, s, d) >= 1 for d in [2, 10, 10 ** 3, 10 ** 6, 10 ** 12, 10 ** 40, 10 ** 100])
        lo_ok = any(swap_sum_closed(t - e, s, d) < 1 for d in [10, 10 ** 3, 10 ** 6, 10 ** 12, 10 ** 40, 10 ** 100])
        return hi_ok and lo_ok

    verdicts = {t: threshold_control(mp.mpf(t) if t != "1/3" else third) for t in ["1/3", "0.30", "0.25", "0.36"]}
    assert verdicts["1/3"] and not verdicts["0.30"] and not verdicts["0.25"] and not verdicts["0.36"]
    print("  [CONTROL] threshold control: " + ", ".join(
        f"t={t}: {'accepts' if v else 'rejects'}" for t, v in verdicts.items()))


# =============================================================================
# 5. THEOREM 4.1: Hypercube Q_m Individual-Edge Separation & Non-Flat Converse
# =============================================================================
def check_alpha_c_lower_bound():
    """Theorem 4.1, alpha_c(Q_m) >= 1/(m+1) through the pullback (Gemini 12-15: bare restriction is not a point).
    h_{F_2} lies in slice beta_* = alpha/(alpha + (1-alpha) c) with side s' = 1/(m c); A3 Cor 3.2(i) needs
    beta_* >= s'/(1+s'). Exact rationals: for every c in [2/m, 1] on a grid and alpha on a grid, the condition holds
    iff alpha >= 1/(m+1), whatever c is. [CONTROL] forgetting to rescale the side (s' = 1/m) moves the threshold."""
    bad_control = 0
    for m in range(2, 9):
        thr = Fraction(1, m + 1)
        cs = sorted({Fraction(2, m) + Fraction(j, 40) * (1 - Fraction(2, m)) for j in range(41)})
        alphas = sorted({Fraction(i, 997) for i in range(1, 997)} | {thr, thr - Fraction(1, 10 ** 9), thr + Fraction(1, 10 ** 9)})
        for c in cs:
            sp = 1 / (m * c)
            assert 0 < sp <= Fraction(1, 2)
            for a in alphas:
                beta = a / (a + (1 - a) * c)
                assert (beta >= sp / (1 + sp)) == (a >= thr), (m, c, a)
                s_wrong = Fraction(1, m)
                if (beta >= s_wrong / (1 + s_wrong)) != (a >= thr):
                    bad_control += 1
    assert bad_control > 0
    print("  [CHECK] alpha_c(Q_m) >= 1/(m+1) via the pullback: for m=2..8, c_h(F_2) on a 41-point grid of [2/m,1] (one point at m=2) and 999 "
          "values of alpha, beta_* >= s'/(1+s') holds exactly iff alpha >= 1/(m+1) (exact rationals)")
    print(f"  [CONTROL] same test with the side not rescaled by c_h(F_2): {bad_control} disagreements (check can fail)")


def verify_theorem_4_1():
    banner("5. THEOREM 4.1: Hypercube Q_m Individual-Edge Separation & Non-Flat Converse")
    check_alpha_c_lower_bound()
    for m in [2, 3, 4, 5, 6]:
        k = 2 ** m
        edges = [(x, x ^ (1 << j)) for x in range(k) for j in range(m) if x < (x ^ (1 << j))]
        M_m = len(edges)
        assert M_m == m * (2 ** (m - 1))
        antipodal = [(x, x ^ (k - 1)) for x in range(k // 2)]
        assert len(antipodal) == 2 ** (m - 1)

        # 5a. Exact cyclic bit-flip double cover: |Q_m(d)>^{x2} >=_LOCC |D_{Q_m}(d)>^{x2}
        e_cnt = {e: 0 for e in edges}
        p_cnt = {p: 0 for p in antipodal}
        for x in range(k):
            cur = x
            for j in range(m):
                nxt = cur ^ (1 << j)
                e_cnt[(min(cur, nxt), max(cur, nxt))] += 1
                cur = nxt
            assert cur == (x ^ (k - 1))
            p_cnt[(min(x, cur), max(x, cur))] += 1
        assert all(c == 2 for c in e_cnt.values())
        assert all(c == 2 for c in p_cnt.values())

        # 5b. [IDENTITY] Enflo equality on the unit cube {0,1}^m in R^m (cannot fail; consistency record):
        # Every edge has length 1 (sum d(e)^2 = m*2^{m-1});
        # every antipodal pair has length sqrt(m) (sum d(x, xbar)^2 = m*2^{m-1}).
        sum_e2 = sum(bin(u ^ v).count("1") for u, v in edges)
        sum_a2 = sum(bin(u ^ v).count("1") for u, v in antipodal)
        assert sum_e2 == m * (2 ** (m - 1))
        assert sum_a2 == m * (2 ** (m - 1))

        # 5c. [CHECK] Exhaustive single-cut check for m = 2, 3: every nontrivial cut crosses >= 1 edge
        # (fails if Q_m were disconnected under the encoding). cD <= 2^{m-1} and the last assert are
        # [IDENTITY] (they follow from cE >= 1 and M_m >= 4 and cannot fail).
        if m <= 3:
            for mask in range(1, 1 << (k - 1)):
                cE = sum(1 for u, v in edges if ((mask >> u) & 1) != ((mask >> v) & 1))
                cD = sum(1 for u, v in antipodal if ((mask >> u) & 1) != ((mask >> v) & 1))
                assert cE >= 1
                assert cD <= 2 ** (m - 1)
                assert cE * (2.0 ** 0.5) + (M_m - cE) > 2.0 ** 0.5

        # 5c'. [CHECK] parity cut: crosses every edge; separates no antipodal pair for even m and all
        # 2^{m-1} pairs for odd m (Theorem 4.1(b) restricts to cuts with c_D(b) >= 1).
        par = [bin(x).count("1") % 2 for x in range(k)]
        cE_par = sum(1 for u, v in edges if par[u] != par[v])
        cD_par = sum(1 for u, v in antipodal if par[u] != par[v])
        assert cE_par == M_m
        assert cD_par == (0 if m % 2 == 0 else 2 ** (m - 1))
        print(f"  [CHECK] m={m}: parity cut has c_E = {cE_par} = M_m, c_D = {cD_par}")

    # 5d. [CHECK] Majority tested at m = 5 only (Tribes is not tested): on the coordinate-matching
    # source of Q_5 the Majority cut separates all antipodal pairs and crosses C(m-1,(m-1)/2) edges
    # per direction, i.e. Theta(2^{m-1}/sqrt(m)), not O((log m/m) 2^{m-1}).
    m_ctrl = 5
    k_ctrl = 2 ** m_ctrl
    # Majority cut: S = {x : popcount(x) >= 3}
    in_S = [bin(x).count("1") >= 3 for x in range(k_ctrl)]
    anti_cross = sum(1 for x in range(k_ctrl // 2) if in_S[x] != in_S[x ^ (k_ctrl - 1)])
    assert anti_cross == 2 ** (m_ctrl - 1)  # ALL 16 antipodal pairs cross majority cut!
    edge_cross_per_dir = [
        sum(1 for x in range(k_ctrl) if x < (x ^ (1 << j)) and in_S[x] != in_S[x ^ (1 << j)])
        for j in range(m_ctrl)
    ]
    assert all(c == math.comb(m_ctrl - 1, (m_ctrl - 1) // 2) for c in edge_cross_per_dir)  # 6 of 16
    # So on m-matchings, the single majority cut gives 6/16 = 3/8 < 1/sqrt(5) = 0.4472 at m = 5.
    assert 6.0 / 16.0 < 1.0 / math.sqrt(5.0)
    # On individual edges, max_{e} 1_S(e) = 1, giving ratio 1/16 > 1/(sqrt(5)*16).
    print(f"  [CHECK] Majority cut, m=5 only (Tribes not tested): crosses {edge_cross_per_dir[0]} = C(4,2) edges per "
          f"direction; matching ratio = 6/16 = {6/16:.4f} < 1/sqrt(5)={1/math.sqrt(5):.4f};")
    print(f"    individual-edge ratio = 1/16 = {1/16:.5f} > 1/(sqrt(5)*16)={1/(math.sqrt(5)*16):.5f}")

    # 5e. [CHECK] Table 1 (Q_m vs G_{m-1}): every entry recomputed in 50 digits and asserted against the
    # value PRINTED in the paper (fails if the table and the formulas disagree).
    # Printed rows: (m, jump, k_Q, k_G, log2 d0(Q_m), first power n with 2^n >= d0(Q_m), log2 d0(G_{m-1}), beta_m(1/2))
    table = [
        (2, "1.414", 4, 4, "9.66", 10, "9.66", Fraction(2, 3)),
        (3, "1.732", 8, 12, "14.69", 15, "21.86", Fraction(3, 4)),
        (4, "2.000", 16, 44, "20.00", 21, "48.00", Fraction(4, 5)),
        (5, "2.236", 32, 172, "25.57", 26, "103.55", Fraction(5, 6)),
        (9, "3.000", 512, 43692, "50.26", 51, "2048.00", Fraction(9, 10)),
    ]
    print("\n  [CHECK] Table 1 entries (Q_m vs A3 diamond graph G_{m-1}, same asymptotic jump sqrt(m)):")
    for m, jump_p, kQ_p, kG_p, lQ_p, n_p, lG_p, beta_p in table:
        k_Q = 2 ** m
        M_m = m * (2 ** (m - 1))
        mp_m = mp.mpf(m)
        log2_Mm = mp.log(M_m, 2)
        log2_d0_Q = mp_m * log2_Mm / (mp.sqrt(mp_m) - 1)
        if abs(log2_d0_Q - mp.nint(log2_d0_Q)) < mp.mpf("1e-40"):
            log2_d0_Q = mp.nint(log2_d0_Q)  # m = 4: exactly 20
        d0_Q = int(mp.floor(mp.power(2, log2_d0_Q))) + 1  # d0(m) as defined in Theorem 4.1(c)
        n_first = d0_Q.bit_length() if (d0_Q & (d0_Q - 1)) else d0_Q.bit_length() - 1
        assert 2 ** n_first >= d0_Q > 2 ** (n_first - 1)
        # strict gap at d = 2^{n_first} (sufficient condition of Theorem 4.1(c)):
        E0_ub = 1 / (mp_m * (2 ** (m - 1))) + log2_Mm / ((2 ** (m - 1)) * n_first)
        ESLOCC_lb = 1 / (mp.sqrt(mp_m) * (2 ** (m - 1)))
        assert E0_ub < ESLOCC_lb
        m_G = m - 1
        k_G = Fraction(2 * (4 ** m_G + 2), 3)
        log2_d0_G = 2 * m_G * (2 ** m_G) / (mp.sqrt(mp_m) - 1)
        beta_half = Fraction(1, 2) / (Fraction(1, 2) + Fraction(1, 2) * Fraction(1, m))  # Cor 2.4 with d_h(e)=1/m
        assert f"{float(mp.sqrt(mp_m)):.3f}" == jump_p
        assert k_Q == kQ_p and k_G == kG_p
        assert f"{float(log2_d0_Q):.2f}" == lQ_p and n_first == n_p
        assert f"{float(log2_d0_G):.2f}" == lG_p
        assert beta_half == beta_p
        print(f"    m={m}: jump={float(mp.sqrt(mp_m)):.3f} | Q_m: k={k_Q:3d}, log2 d0={float(log2_d0_Q):6.2f}, "
              f"d0={d0_Q if m < 5 else '...'}, first 2^n >= d0: n={n_first} | G_{m_G}: k={int(k_G):5d}, "
              f"log2 d0={float(log2_d0_G):7.2f} | beta_m(1/2)={beta_half}  == printed")
    # [CONTROL] a mis-printed entry is rejected: log2 d0(G_8) with the threshold Theta(m 2^m) that v1's
    # abstract stated in place of A3's formula would not reproduce the printed 2048.00.
    assert f"{float(8 * 2 ** 8 / (mp.sqrt(9) - 1)):.2f}" != "2048.00"

    # 5f. Non-flat deformed-Renyi order on Q_m (Theorem 4.1(d)). [CHECK] beta_m(alpha) is computed from
    # Corollary 2.4's beta* = alpha/(alpha + (1-alpha) d_h(e)) with d_h(e) = 1/m and compared, in exact
    # rationals, with the closed form m*alpha/(1+(m-1)*alpha) of Theorem 4.1(d) (fails if mis-derived).
    for m in [2, 3, 4, 8, 16]:
        for al in [Fraction(1, 2), Fraction(3, 5), Fraction(9, 10)]:
            b_cor = al / (al + (1 - al) * Fraction(1, m))
            assert b_cor == m * al / (1 + (m - 1) * al)
            assert al < b_cor < 1
    p = np.array([0.8, 0.2])
    H1 = -np.sum(p * np.log2(p))
    H_half = math.log2(np.sum(p ** 0.5)) / 0.5
    print(f"\n  Non-flat qubit edge |sigma> (p=(0.8, 0.2)): H_1={H1:.6f}, H_{{1/2}}={H_half:.6f}")
    for m in [2, 4, 8, 16]:
        bf = Fraction(1, 2) / (Fraction(1, 2) + Fraction(1, 2) * Fraction(1, m))
        beta_m = float(bf)
        H_bm = math.log2(np.sum(p ** beta_m)) / (1.0 - beta_m)
        assert H1 < H_bm < H_half
        M_m = m * 2 ** (m - 1)
        # subdominant: at d = 2, log2(M_m)/2^{m-1} vs H_beta/(m 2^{m-1}); ratio m log2 M_m / H_beta >= m log2 M_m / log2(dim)
        ratio = m * math.log2(M_m) / H_bm
        assert ratio >= m * math.log2(M_m) / math.log2(len(p))
        print(f"    Q_{m:2d}: beta_m(1/2) = {bf} = {beta_m:.5f} -> H_beta_m = {H_bm:.6f} < H_1/2 = {H_half:.6f}; "
              f"additive term / H-term = {ratio:.1f}")


# =============================================================================
# 6. PROPOSITION 5.1: Bare Hyperbolic Tripod (star tree) & Minimal H^2 Test Cases
# =============================================================================
def verify_proposition_5_1():
    banner("6. PROPOSITION 5.1: Symmetric Hyperbolic Tripod & Minimal H^2 Tests")

    def hyp_dist_mp(r1, th1, r2, th2):
        """Hyperbolic distance in H^2 between points given in geodesic polar coordinates (r, theta)."""
        val = mp.cosh(r1) * mp.cosh(r2) - mp.sinh(r1) * mp.sinh(r2) * mp.cos(th1 - th2)
        return mp.acosh(max(mp.mpf(1), val))

    # 6a. Symmetric 4-point hyperbolic tripod for R in {0.1, 0.5, 1, 2, 3, 5}.
    # [CHECK] All six distances are computed from coordinates (O at the origin, A, B, C at radius R and
    # angles 0, 120, 240 deg), not from the formulas being tested; they are compared with
    # L = arccosh(1.5 cosh^2 R - 0.5), with the star-tree condition (all three opposite sums equal,
    # Buneman deficit 0) and with the CVZ singleton wire distances d_{F^theta}(u,v) = theta_u + theta_v
    # (the value of F^theta on an EPR pair between u and v) for theta = (1-3a, a, a, a), a = L/(2R+2L),
    # normalised by R + L. FAILS if L, a, or the star-tree claim were wrong.
    for R_str in ["0.1", "0.5", "1", "2", "3", "5"]:
        R = mp.mpf(R_str)
        pts = [(mp.mpf(0), mp.mpf(0)), (R, mp.mpf(0)), (R, 2 * mp.pi / 3), (R, 4 * mp.pi / 3)]
        Dc = [[hyp_dist_mp(*p, *q) for q in pts] for p in pts]
        L = mp.acosh(mp.mpf("1.5") * mp.cosh(R) ** 2 - mp.mpf("0.5"))
        assert all(abs(Dc[i][j] - L) < mp.mpf("1e-40") for i in range(1, 4) for j in range(1, 4) if i != j)
        assert all(abs(Dc[0][i] - R) < mp.mpf("1e-40") for i in range(1, 4))
        assert mp.sqrt(3) * R < L < 2 * R
        # Gram eigenvalue 3*R^2 - L^2 < 0 (strictly non-Euclidean for every R > 0)
        lam_min = 3 * R * R - L * L
        assert lam_min < 0
        opp = [Dc[0][1] + Dc[2][3], Dc[0][2] + Dc[1][3], Dc[0][3] + Dc[1][2]]
        bun = max(opp) - sorted(opp)[1]
        assert bun < mp.mpf("1e-40")  # tree metric: the two largest opposite sums agree
        mass = R + L
        a = L / (2 * R + 2 * L)
        theta = [1 - 3 * a, a, a, a]
        assert theta[0] > 0 and a > 0
        assert (3 - mp.sqrt(3)) / 4 < a < mp.mpf(1) / 3
        dev = max(abs((theta[i] + theta[j]) - Dc[i][j] / mass) for i in range(4) for j in range(4) if i != j)
        assert dev < mp.mpf("1e-40")
        print(f"  [CHECK] Sym tripod R={R_str:3s}: L/R={float(L/R):.6f} in (sqrt(3),2), "
              f"3R^2-L^2={float(lam_min):+.6f} < 0, Buneman deficit={mp.nstr(bun, 2)}, a={float(a):.6f}, "
              f"max |theta_u+theta_v - d/(R+L)| = {mp.nstr(dev, 2)}")
    # [CONTROL] the same comparison with a = L/(2R) (a wrong normalisation) must fail.
    R = mp.mpf(1)
    L = mp.acosh(mp.mpf("1.5") * mp.cosh(R) ** 2 - mp.mpf("0.5"))
    a_bad = L / (2 * R)
    assert abs(2 * a_bad - L / (R + L)) > mp.mpf("1e-3")
    print("  [CONTROL] tripod with a = L/(2R) instead of L/(2R+2L): mismatch "
          f"{mp.nstr(abs(2 * a_bad - L / (R + L)), 6)} (comparison can fail)")

    # 6b. Perturbed 4-point tripod: O at origin, A, B, C at R=3 and angles 0, 90, 210 deg
    # (angular gaps 90, 120, 150 deg): non-Euclidean AND non-tree, exact 6-cut decomposition. [CHECK]

    R3 = mp.mpf(3)
    pts4 = [(mp.mpf(0), mp.mpf(0)), (R3, mp.mpf(0)), (R3, mp.pi / 2), (R3, 7 * mp.pi / 6)]
    D4 = [[hyp_dist_mp(*p, *q) for q in pts4] for p in pts4]
    D4_np = np.array([[float(D4[i][j]) for j in range(4)] for i in range(4)])
    G4 = np.array([[0.5 * (D4_np[0, i] ** 2 + D4_np[0, j] ** 2 - D4_np[i, j] ** 2) for j in range(1, 4)] for i in range(1, 4)])
    min_eig4 = float(np.linalg.eigvalsh(G4).min())
    sums4 = sorted([D4_np[0, 1] + D4_np[2, 3], D4_np[0, 2] + D4_np[1, 3], D4_np[0, 3] + D4_np[1, 2]])
    bdef4 = sums4[2] - sums4[1]
    assert min_eig4 < -5.0 and bdef4 > 0.2
    # Exact nonnegative cut decomposition on [{0},{1},{2},{3},{0,1},{0,3}]
    cuts4 = [{0}, {1}, {2}, {3}, {0, 1}, {0, 3}]
    pairs4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    A4 = np.array([[1.0 if ((u in S) != (v in S)) else 0.0 for S in cuts4] for u, v in pairs4])
    b4 = np.array([D4_np[u, v] for u, v in pairs4])
    w4 = np.linalg.solve(A4, b4)
    assert np.all(w4 > 0)
    assert np.linalg.norm(A4 @ w4 - b4) < 1e-14
    print(f"  [CHECK] Perturbed 4-pt tripod (angles 0,90,210 deg, R=3): min_Gram_eig={min_eig4:.6f} < 0, "
          f"buneman_def={bdef4:.6f} > 0, all 6 cut weights > 0 (min={w4.min():.6f})")
    # Print the decomposition itself (Gemini 12-15: the paper should state it, not only point here).
    dnames = ["O", "A", "B", "C"]
    print("    distances: " + ", ".join(f"d({dnames[u]},{dnames[v]})={b4[i]:.5f}" for i, (u, v) in enumerate(pairs4)))
    print("    cut weights: " + ", ".join("{" + ",".join(dnames[x] for x in sorted(S)) + "}=" + f"{w4[i]:.5f}"
                                       for i, S in enumerate(cuts4)))
    print(f"    reconstruction residual |A w - d| = {np.linalg.norm(A4 @ w4 - b4):.1e}")
    # [CONTROL] Not every asymmetric placement is non-tree: at angles 0, 130, 230 deg, d(A,B) = d(A,C), the two
    # largest opposite-pair sums tie, the Buneman deficit is 0 and the {O,C}|{A,B} cut weight is 0.
    pts4c = [(mp.mpf(0), mp.mpf(0)), (R3, mp.mpf(0)), (R3, 13 * mp.pi / 18), (R3, 23 * mp.pi / 18)]
    D4c = [[hyp_dist_mp(*p, *q) for q in pts4c] for p in pts4c]
    sums4c = sorted([D4c[0][1] + D4c[2][3], D4c[0][2] + D4c[1][3], D4c[0][3] + D4c[1][2]])
    bdef4c = sums4c[2] - sums4c[1]
    b4c = np.array([float(D4c[u][v]) for u, v in pairs4])
    w4c = np.linalg.solve(A4, b4c)
    assert abs(bdef4c) < mp.mpf("1e-30") and abs(w4c[5]) < 1e-12
    print(f"  [CONTROL] tripod at angles 0,130,230 deg (R=3): buneman_def={mp.nstr(bdef4c, 3)}, "
          f"weight on {{O,C}} = {w4c[5]:.1e}: a tree metric, so asymmetry alone is not enough (check can fail)")

    # 6c. 5-point center + hyperbolic square S_5(R) in H^2.
    # [CHECK] All 10 distances are computed from coordinates (O at the origin; A, B, C, D at radius R and
    # angles 0, 90, 180, 270 deg) and compared with the 8-cut Crofton sum: weight w1 = s - R on each leaf
    # singleton {A},{B},{C},{D} and w2 = R - s/2 on each adjacent pair {A,B},{B,C},{C,D},{D,A}, with
    # s = arccosh(cosh^2 R). The Gram eigenvalue on (1,1,1,1) and the Buneman deficit are computed from the
    # coordinate distances. FAILS if s, w1, w2 or the cut list were wrong.
    names = ["O", "A", "B", "C", "D"]
    cuts5 = [({"A"}, "w1"), ({"B"}, "w1"), ({"C"}, "w1"), ({"D"}, "w1"),
             ({"A", "B"}, "w2"), ({"B", "C"}, "w2"), ({"C", "D"}, "w2"), ({"D", "A"}, "w2")]
    for R_str in ["0.5", "1", "2", "3"]:
        R = mp.mpf(R_str)
        pts = [(mp.mpf(0), mp.mpf(0))] + [(R, j * mp.pi / 2) for j in range(4)]
        Dc = [[hyp_dist_mp(*p, *q) for q in pts] for p in pts]
        s = mp.acosh(mp.cosh(R) ** 2)
        assert abs(Dc[1][2] - s) < mp.mpf("1e-40") and abs(Dc[1][3] - 2 * R) < mp.mpf("1e-40")
        assert mp.sqrt(2) * R < s < 2 * R
        w = {"w1": s - R, "w2": R - s / 2}
        assert w["w1"] > 0 and w["w2"] > 0
        dev = mp.mpf(0)
        for i in range(5):
            for j in range(i + 1, 5):
                cut_sum = sum(w[lab] for S, lab in cuts5 if (names[i] in S) != (names[j] in S))
                dev = max(dev, abs(cut_sum - Dc[i][j]))
        assert dev < mp.mpf("1e-40")
        mass5 = sum(w[lab] for _, lab in cuts5)
        assert abs(mass5 - 2 * s) < mp.mpf("1e-40")
        # Gram matrix at O on {A,B,C,D} from coordinate distances; eigenvalue on (1,1,1,1)
        G = [[(Dc[0][i] ** 2 + Dc[0][j] ** 2 - Dc[i][j] ** 2) / 2 for j in range(1, 5)] for i in range(1, 5)]
        lam_all1 = sum(G[0][j] for j in range(4))  # row sum = eigenvalue on (1,1,1,1) (G is circulant)
        assert all(abs(sum(G[i][j] for j in range(4)) - lam_all1) < mp.mpf("1e-40") for i in range(4))
        assert lam_all1 < 0 and abs(lam_all1 - (2 * R * R - s * s)) < mp.mpf("1e-40")
        opp = sorted([Dc[1][2] + Dc[3][4], Dc[1][4] + Dc[2][3], Dc[1][3] + Dc[2][4]])
        bdef5 = opp[2] - opp[1]
        assert bdef5 > 0 and abs(bdef5 - (4 * R - 2 * s)) < mp.mpf("1e-40")
        print(f"  [CHECK] 5-pt S_5(R={R_str:3s}): s/R={float(s/R):.6f}, w1={float(w['w1']):.5f}, w2={float(w['w2']):.5f}, "
              f"10 coordinate distances vs 8-cut sum: max dev {mp.nstr(dev, 2)}; mass=2s={float(mass5):.5f}, "
              f"Gram_eig(1,1,1,1)={float(lam_all1):+.5f} < 0, buneman={float(bdef5):.5f} > 0")
    # [CONTROL] dropping one adjacent-pair cut must break the distance match.
    R = mp.mpf(1)
    pts = [(mp.mpf(0), mp.mpf(0))] + [(R, j * mp.pi / 2) for j in range(4)]
    Dc = [[hyp_dist_mp(*p, *q) for q in pts] for p in pts]
    s = mp.acosh(mp.cosh(R) ** 2)
    w = {"w1": s - R, "w2": R - s / 2}
    dev_bad = max(abs(sum(w[lab] for S, lab in cuts5[:-1] if (names[i] in S) != (names[j] in S)) - Dc[i][j])
                  for i in range(5) for j in range(i + 1, 5))
    assert dev_bad > mp.mpf("1e-3")
    print(f"  [CONTROL] S_5 with the cut {{D,A}} dropped: max dev {mp.nstr(dev_bad, 6)} (comparison can fail)")


if __name__ == "__main__":
    verify_theorem_2_1()
    verify_lemma_2_2()
    verify_theorem_2_3_and_cor_2_4()
    verify_section_3()
    verify_theorem_4_1()
    verify_proposition_5_1()
    print("\n" + "=" * 78)
    print("ALL A4 CHECKS PASSED")
    print("=" * 78)
