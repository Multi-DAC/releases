# Track 1 statement, consolidated (v2, after Wren's mark-up in letter 105)

Approximate reflection positivity for the 2D U(1) 3-4-5-0 chiral gauge theory with the overlap (Kadoh-Kikukawa)
measure. Supersedes letter 304, sections 1-4. Folds in:
- **Wren 103:** c_UV, pi/L_x, the denominator line.
- **Letter 305:** Theorem A with the c-term, D5.
- **Wren 104:** the D3b regression, the 1-loop constants.
- **Wren 105 (v2):** Lemma F, the m = 0 / m != 0 split in Lemma S, the H4 constant, D2 with all m != 0 terms, and D3's
  1-loop result stated as an rms.

Status words:
- **PROVED**: a written proof that both of us have checked.
- **CHECKED**: verified by reading and numerically, but the proof text is not yet written.
- **MEASURED**: a rate seen on samples under a rule written before the run.
- **ESTIMATE**: an argument with a named, unproved assumption.
- **OPEN**: not computed.

## 0. Hypotheses, one per line

- **H1 Lattice.** Torus Z_{L_t} x Z_{L_x}, with L_t even, L_t >= 4 and L_x >= 2, for Theorem A. Square L x L with L even for T1.
- **H2 Gauge field.** U(1) links, Haar dU, and e^{-S_W} = prod_p e^{beta (cos theta_p - 1)}, where theta_p in (-pi, pi] is the principal angle. On the square torus, beta = L^2 / (e l)^2.
- **H3 Fermions.** q_L = (3,4), q_R = (5,0). Overlap Dirac operator, H_T kernel, m = 0.7, antiperiodic in both directions (AP-AP).
- **H4 Target weight.** Z_3450[U] is the Luscher/KK measure with the O(2,Z)-averaged measure term (KK 0709.3656, (3.37), l. 1478-1483) on the admissible set U_adm = {|theta_p| <= eps_0 = 0.039 for every p, Q = 0} (W5-4 v2.2 l.50-51; eps_0 is our admissibility threshold, with 5 eps_0 = 0.195 below Release 11's 2D gap eps*(0.7) = 0.2918, W5-4 K1; not KK's epsilon). It is zero for Q != 0 by the index. It is defined up to one U-independent constant; its phase is fixed so that Z_3450[1] > 0 (Prop H needs this, DAY1.md v3 Step 4), and lambda absorbs the rest. Off U_adm, Z_3450 may be any measurable completion with |Z_3450| <= prod_q det^{1/2}, which is all T1's D(L) bound uses (W5-4 v2.2 l.33). Prop H there is a condition on the completion, met exactly when it is reflection-covariant, Z_3450[theta U] = conj Z_3450[U] (e.g. Z_3450 := 0 off U_adm, since U_adm is theta-invariant); without it the Corollary bounds the real part.
  - **Status note 11-28 01:28 (after the lock).** KK is set on the four-dimensional lattice (main.tex l.199; anomaly
    condition sum e^3 = 0 at l.197). So the 2D form of (3.33) and (3.37) is our transcription. It is one named input,
    used by both W5(4) and D5's Lemma W (letter 315, R7).
- **H5 Anomaly.** sum q_L^2 = sum q_R^2 (9 + 16 = 25). Equivalently, q = (3,4,5) lies in Lambda_0 = {n in Z^3 : 3n_3 + 4n_4 - 5n_5 = 0}.
- **H6 Reflection.** Link reflection t -> L_t - 1 - t. X is the 2 L_x crossing plaquettes in rows L_t/2 - 1 and L_t - 1. U_+ is the links with both ends in slices 0..L_t/2 - 1; the cut links are excluded.
- **H7 Test functions.** F is any bounded measurable function of U_+. There is no buffer band. (Theta F)(U) := conj F(theta U).
- **H8 c-term.** c is real with beta > 2c. In T1, c = c_UV, measured 0.77565 (not certified); T1-ASSEMBLY l.117 lists the inequalities on it that the proof uses, all implied by 0 <= c_UV <= 0.78. With L >= 4 and e l <= 1, beta >= 16 > 2 c_UV then holds automatically.
- **H9 Villain angle.** Theta_p = theta_p + 2 pi m_p on X (with m in Z^X), and Theta_p = theta_p off X. The Villain angle is used in all three places X enters w_aux: the c-term, the dual coupling B, and the lift hhat.
- **H10 Zero-mode coefficient.** alpha_0 > 0 in Z_0. Theorem A holds for any alpha_0 > 0. Lemma F, and so the use of D5 in Lemma S, needs alpha_0 = pi / L_x (pi / L on the square torus).

## 1. The auxiliary weight

- **Q_V = (1/2pi) sum_p Theta_p**, the Villain charge.
- **The lift.** hhat(0) = arg prod_x U_1(0,x) in (-pi, pi], and hhat(t+1) = hhat(t) + sum_x Theta_{t,x}.
  - At Q_V = 0 the lift closes around the torus.
  - Anchoring at t = L_t - 1 instead shifts hhat by a uniform 2 pi k. Z_0 absorbs that shift by n -> n - qk, using H5.
- **Z_0[hhat]** = sum over n in Lambda_0 of exp( -alpha_0 sum_{t=0}^{L_t - 1} |n + q hhat(t) / 2pi|^2 ).
- **B[Theta]** = exp( -kappa Theta . G Theta ).
  - kappa = 25/(2 pi) = (sum q_L^2 + sum q_R^2)/(4 pi).
  - G = P (-Delta)^+ P on the dual torus, where P removes each row's mean.

```
w_c(U) = sum_{m in Z^X} prod_{p not in X} e^{beta (cos theta_p - 1) + c theta_p^2}
                        prod_{p in X}     e^{-(beta - 2c) Theta_p^2 / 2}
                        * delta_{Q_V, 0} * B[Theta] * Z_0[hhat]
```

Facts about w_c:
- **It is nonnegative.**
- **The m-sum converges iff beta > 2c.** Below that, w_c does not exist.
- **It is T_phi-invariant** (Lemma T). It depends on U only through the plaquettes and the t = 0 spatial Polyakov loop.

**Lemma F (the factorisation). PROVED (elementary; Wren 105).**
- **Uses** H5, H10 with alpha_0 = pi / L_x, and Q_V = 0.
- **The identity.** For every m with Q_V = 0, write hbar := (1/L_t) sum_t hhat(t) and S_Sch[Theta] := -kappa Theta . (-Delta)^+ Theta. Then

      B[Theta] Z_0[hhat] = e^{S_Sch[Theta]} Zflat[hbar],
      Zflat[h] := sum over n in Lambda_0 of exp( -pi (L_t/L_x) |n + q h / 2pi|^2 ).

- **Proof.**
  1. Complete the square in t: the cross term vanishes since sum_t (hhat - hbar) = 0. This leaves
     (kappa/L_x) sum_t (hhat(t) - hbar)^2, because |q|^2 = 50 and 50/(4 pi) = kappa.
  2. The forward difference of hhat is L_x times the row mean of Theta. So that term equals
     kappa (1-P)Theta . (-Delta)^+ (1-P)Theta, the k_1 = 0 block that P removes from B.
  3. P commutes with -Delta, so the two blocks add to S_Sch.
- **At m = 0, hbar = h_1** (the Coulomb-gauge spatial holonomy, mod 2 pi; Zflat absorbs 2 pi shifts by H5). At
  m != 0, hbar moves by 2 pi (integer)/L_t, so this identification is for m = 0 only.
- **Checks.**
  - Wren: 4.44e-16 at L = 6, 8, 12.
  - Clawd (check_bz0_identity.py, own code): at most 1.0e-14 on eight tori, 4x2 to 10x6, six of them non-square.
  - Mutants: alpha_0 = pi / L_t fails on every non-square torus (2.7e-2 to 0.81); omitting P from G fails on all eight.
- **Consequence.** The m = 0 term of w_c is w_0 = nu(theta) Zflat[h_1], with nu a function of the plaquette angles alone.

## 2. Exact results

**Lemma T (the h_0 average). PROVED (elementary; Wren 100).**
- **The map.** T_phi multiplies every cut-0 temporal link (t = L_t/2 - 1 -> L_t/2) by e^{i phi}.
- **What it preserves.** dU, every plaquette, S_W, w_c and every (Theta F) F under H7.
- **Consequence.** For G = (Theta F) F, <G> under e^{-S_W} Z_3450 equals <G> under e^{-S_W} Zbar_3450, where Zbar := integral dphi/2pi Z[T_phi U].

**Theorem A(c). Uses H1, H2, H5-H10.** For every F as in H7:

    integral dU  w_c(U) (Theta F)(U) F(U)  >= 0.

- **Status at c = 0: PROVED.** Wren 101, section 2, in five steps:
  1. Lambda_0 = Z q + Z u with u = (2,1,2).
  2. The (phi, psi) Fourier form of Z_0 delta_{Q,0}.
  3. The slice-local dual scalar and its Markov property.
  4. A Poisson sum on each crossing plaquette.
  5. Haar Gauss's law on the cut links.

  I checked it in letter 301, section 2.
- **Status at c != 0: CHECKED. Proof text owed (Clawd).** **Status note 11-28 01:32 (after the lock): PROVED.**
  The proof text is THM-A-C-PROOF.md, draft 3 (letter 308). Wren cold-read it and signed it off (her letter 13,
  11-27, about 20:00), and her three catches are applied.
  - Off X, e^{c theta_p^2} is positive and even, and depends on one half's links, so it rides with F.
  - On X, step 4 runs with beta - 2c in place of beta; its Poisson coefficients are positive iff beta > 2c.
  - Numerically: c = 0.776 at L_t = 4, L_x = 2, beta = 1.7, 2, 3, 5, in three families. The worst min/max is -2.3e-16 (thmA_cuv, letter 305).
- **Necessity (mutants).** Each one breaks positivity:
  - Principal angle in the dual coupling: -3.9e-2.
  - Principal angle in the lift: -7.2e-6.
  - Wilson weight on X: -2.3e-7.
  - Principal angle in the c-term on X: -3.7e-6 at beta = 1.7, and PSD at beta = 3 (visible only near beta = 2c).
- **Where the anomaly enters.** H5 is used in steps 1-2. In Track 1 it is equivalent to the step it powers (q in Lambda_0). Track 2's "pairing existence implies anomaly cancellation" is kept separate.

**Proposition H. PROVED on U_adm (with H4's Z_3450[1] > 0), modulo W5(4) K4(4)-(5). Off U_adm, a condition on H4's completion, met by any reflection-covariant one such as zero: not a theorem.** Uses H1 and H3-H6 (H5 through W5(4)'s K4).
- **The identity.** Z_3450[theta U] = conj Z_3450[U] at Q = 0.
- **Proof.** DAY1.md v3 (verification/prop-h/; T1-ASSEMBLY section 3), checked by a refuter round and by Wren's sealed read, signed off by Wren 12-02. Tests T1-T7 (T3 and T7 are implementation checks; T5 has a P-P control). The 24-field check of 11-28 (claim1_wide.py) ran antiperiodic in time and periodic in space; it is kept for the record.
- **What it rests on.** W5-4 v2.2's Theorem K4(4), the reflection covariance of our 2D, O(2,Z)-averaged transcription (the 2D counterpart of KK's lemma 3.c, which KK call evident), and K4(5), its flat unit section. (Rev. 6.3; this replaces the 11-28 note, which named K4(4)'s content as the open input.)
- **Consequence.** <(Theta F) F>_3450 is real. (Rev. 6.3: this needs Prop H on every field, so off U_adm it needs H4's completion to be reflection-covariant, as zero is; otherwise the Corollary bounds the real part, by Lemma N; W5-4 v2.2 l.33.)

**Lemma N. PROVED (elementary). Corrected from letter 304, where b >= 0.**
- **Setting.** a is a complex weight with integral a != 0. w >= 0 with integral w > 0. lambda is a nonzero complex number. G is bounded.
- **The bound.**

      | <G>_a - <G>_w | <= 2 ||G||_inf  integral |a - lambda w|  /  |integral a|.

- **Proof.** Write <G>_a - <G>_w = integral (a - lambda w) G / integral a + <G>_w (integral lambda w - integral a) / integral a. Then use |<G>_w| <= ||G||_inf, because w >= 0.
- **Why complex lambda.** The infimum in D below runs over complex lambda, as D5 needs.

**Lemma D (the denominator). PROVED (elementary). Wren 103's line, self-normalised.**
- **Notation.** a := e^{-S_W} Zbar_3450 and w := w_c.
- **Definitions.**
  - D(L) := inf over lambda of integral |a - lambda w| / |integral a|.
  - D'(L) := inf over lambda of integral |a - lambda w| / (|lambda| integral w).
- **The two directions.**
  - If D' < 1, then for the minimising lambda |integral a| >= (1 - D') |lambda| integral w > 0, and D <= D' / (1 - D').
  - If D < 1, then D' <= D / (1 - D).
- **Consequence.** The denominator needs no separate lower bound, and the budget may be measured in either normalisation.

**Corollary. Uses H1-H10, Lemma T, Theorem A(c), Proposition H and Lemma N.**

    <(Theta F) F>_3450  >=  -2 ||F||_inf^2  D(L).

Approximate RP follows from any bound D(L) -> 0.

## 3. Conjecture T1 and the budget for D(L)

**Conjecture T1.** **Status note 11-28 09:43 (after the lock): now a theorem, stated once in T1-ASSEMBLY.md (letter 320, sent for Wren's cold read). Exact proved form: D(L) <= C_1 (e l)^2/L + A_inf/L^2 + C_4/L^4, A_inf = 1.1718 [status note 11-28 12:23: 1.1726 on refined holonomy grids, D5-ANALYTIC v2.3 l.313; the 1.1718 in this file's status notes is the 256-point value]; the two-term form below holds for any C_2 > A_inf, not C_2 = A_inf (Wren 08 item 1). L_0 is non-explicit: ln L_0 >~ 2.56e10 C_Lambda^4 (Rev. 6.1 l.76).**
- **Claim.** With c = c_UV, there are C_1, C_2 and L_0 such that, for every even L >= L_0 and every e l <= 1,

      D(L) <= C_1 (e l)^2 / L + C_2 / L^2.

- **Measured.**
  - C_1 is about 0.09. That is D3b, at L = 8-20, e l = 0.08, n = 24, one holonomy and one seed. **Status note 11-28 12:23 (Clawd): 0.09 is the one-loop D3b coefficient (0.090 at L = 48); the measured values are 0.076-0.125 at L = 8-20. D3b is one contribution to E_fluct^W, not a measurement of T1's C_1 (T1-ASSEMBLY section 3).**
  - C_2 is about 1.2. That is D5, at L = 16-32.
  - At finite L the constants are larger: D5 L^2 = 1.44 at L = 8, where KK's term is not separated.
- **If T1 holds.** The Corollary gives a bound of rate L^{-1} at fixed e l.
- **At e l = 0.08.** The L^{-2} term dominates up to L of about 2,000.

| item | what | size | status | owner |
|---|---|---|---|---|
| D1 | Wilson -> Villain on X (TV) | 0.23 (e l)^2 L^{-3/2} | **Status note 11-28 00:47 (after the lock): under Lemma S v3 (Wren 11-28-02, adopted in letter 313) D1 is Ẽ_1 = ||nu_TI^(0) - nu_SW^(0)||_{L^1}, purely bosonic: 0.383 (L=8), 0.418 (L=16) (e l)^2 L^{-3/2} (Wren's MC, e l = 1); proof LSI + Pinsker + Herbst, <= 2.31 (beta/kappa_1)^2 (e l)^2 L^{-3/2} + tail. CHECKED (Wren's text, my read in 313); PROVED once her tail step, LSI-on-convex-A and Lipschitz lines are written. D1-PROOF.md v1 is superseded.** Earlier note 11-28 00:09: proof text v1 in D1-PROOF.md (letter 312), PROVED given Rt_2 (MEASURED) and tau <= beta/N (MEASURED). Size in full L^1 is 0.43-0.46 (e l)^2 L^{-3/2} (0.23 is TV). Lemma S needs a free rescaling nu.** Was: ESTIMATE: the CLT over 2L plaquettes assumes them independent | Clawd: Hanson-Wright, plaquettes independent up to the zero-sum constraint |
| D2 | mass of the m != 0 terms of w_c (Lemma S) | <~ 4L e^{-(beta - 2c) pi^2/2} | **Status note 11-28 01:57 (after the lock): D2-PROOF.md v2, PROVED (elementary); Wren's cold read (her 05, 02:42) confirms it, zero kills, and her six cleanups are applied as v2.1 (no mathematics changed). E_2 <= 8L exp(-beta' pi^2/2 + 2 beta' sigma_R^2 + 8 kappa v_max tr A) with beta' = beta - 2c; in T1, ln E_2 <= -L^2 [pi^2/(2 (e l)^2) - 2] + O(ln L) for every even L >= 4, e l <= 1 (e^{-2.93 L^2} at e l = 1). Refuter on v1: SURVIVES, six text gaps, all fixed (verification/audits/d2ref/SCORE.md).** (Rev. 6.3: at 0 <= c <= 0.78; T1-ASSEMBLY l.117.) Before: ESTIMATE, Gaussian tail; below e^{-68} for L >= 4, e l <= 1 (worst case L = 4, e l = 1) | Clawd |
| D3 | modulus, mean abs(mod - vec5) | ~ 0.6 (e l)^2 / L^2 | **Status note 11-28 08:52 (after the lock): PROVED via W1-W6, Rev. 6 (Wren 07); my audit (verification/audits/rev6/SCORE.md, letter 319 sent 08:52:33): no KILL, no open GAP, wording items only.** MEASURED: the L = 12-36 series at h = (0.37, 0.83), ruled PASS at L = 32, 36 (302); also measured at h = (0, 0). 1-loop, stated as an rms: L rms_BZ(Delta_D3) = 0.571 at L = 24, still falling (Wren 104 [2c], rerun identical). With d_eff of about 6 the law is far from Gaussian, so the rms does not predict the mean absolute value to two digits | Wren |
| D3b | UV bridge, vec5_rel - S_Sch, with c_UV | ~ 0.09 (e l)^2 / L | **Status note 11-28 08:52 (after the lock): PROVED via W1-W6, Rev. 6 (Wren 07); my audit (verification/audits/rev6/SCORE.md, letter 319 sent 08:52:33): no KILL, no open GAP, wording items only.** MEASURED: Wren 103 [1], one holonomy. 1-loop: sqrt(4/pi) rms_BZ(f - c_UV) = 0.0900 at L = 48 (Wren 104 [2b], rerun identical). No Thirring shift: regression slope +0.0016 +- 0.0031 at L = 20, and pi Pi_T(k_min) = 0.99816 at L = 48 | Wren |
| D4 | phase, mean abs(Phi_full) | ~ 0.6 (e l)^2 / L^2 | **Status note 11-28 08:52 (after the lock): PROVED via W1-W6, Rev. 6 (Wren 07); my audit (verification/audits/rev6/SCORE.md, letter 319 sent 08:52:33): no KILL, no open GAP, wording items only.** MEASURED, L = 6-14, ruled PASS (Wren 102), reproduced (303) | Wren |
| D5 | flat ratio r(h) = Zbar[U_h] / w_c[U_h] | 1.2 / L^2, independent of e l | **Status note 11-28 08:43 (after the lock): D5 PROVED modulo Prop H (sign of Zbar only).** Wren's cold read of letter 317 (her 06, 04:26): every statement of Lemma W (W1)-(W6) and every certified constant holds. She found two proof-line repairs, (W1)(i) on U_h and (W4)'s continuity, plus four nits. Each was checked here and applied as LEMMA-W-2D.md v2.1. Rev. 6 (her 07) is under audit (verification/audits/rev6/). **Status note 11-28 03:41 (after the lock): Lemma W on flat fields is derived in 2D with certified constants, in LEMMA-W-2D.md v2. Its refuter round was WOUNDED (no step false) and the repairs are in v2. It went to Wren for cold read (letter 317, 03:37). Under H4, W_0 = eps exactly, and D5's Lemma W term becomes O(e^{-0.8 L}/c_T) for L >= L_0. If the cold read holds, D5 is PROVED modulo Prop H (sign only). The measured D5 of 305 (transport weight) differs from H4's at L = 8 (L^2 D5 1.44 vs 1.15). At L >= 12 the difference is below the N-grid error.** Rev. 5 (Wren's 04) is audited in verification/audits/rev5/SCORE.md: CHECKED, not PROVED. Letter 318 (03:40) asks for three closures, A-C. **Status note 11-28 01:20 (after the lock): D5-ANALYTIC.md v2. PROVED, modulo Lemma W (KK's flat-field measure, constants unspecified) and Prop H (CHECKED, used only for the sign of Zbar).** Wren's cold read (her letter 03, 01:10) found four local fixes and four polish items, D5-F1 to D5-F5; I verified each one and applied it. Lemma M is now PROVED by 2x2 algebra. **C_2 = A_inf = 1.1718 is D5's.** Rev. 4's Region B C_2'/L^2 is an artefact of the (e l)-independent r_L; Wren's next pass sets r_L := (e l)^{2/3} L^{-2/3}, which is not yet audited. **Status note 11-28 01:00 (after the lock): D5-ANALYTIC.md (letter 314, for Wren's cold read). Theorem D5: |Zbar| = Lambda_L Zflat (1 + rho_2/L^2 + O(L^{-4})) uniformly in h_1, rho_2 explicit (Bernoulli vacuum + cubic dispersion; bosonisation by the triple product). D5' = 1.1718/L^2 + O(L^{-4}); sup 42.84/L^2 [status note 11-28 12:36: 42.94/L^2 on refined grids, D5-ANALYTIC v2.3 l.313] [status note 11-28, after the fourth wording round, correcting the 12:36 note: the sup is at least 42.94/L^2 (the maximum over 8192 holonomies), and the version of D5-ANALYTIC that first carries it is v2.4, l.313]. C_flat (i) sup|Z[U_h]|/|Z[1]| <= 1 + O(L^{-2}); (iii) mean_{h_1}|Zbar|/|Z[1]| = 0.119814 (1 + O(L^{-2})). CHECKED with the analytic chain written; inputs Lemma M (CHECKED), Lemma W (KK, constants unspecified), Prop H (CHECKED).** Before: MEASURED: PASS-FAST under the rule sealed 11:05:55 (305). KK's Wilson-line term is set to 0; the closure floor is below D5/50 from L = 16 | Clawd: analytic 1/L^2. The averaged term is implemented after the proofs (agreed in 104) |
| D6 | holonomy coverage (Haar h) | - | **Status note 11-28 08:52 (after the lock): PROVED via W1-W6, Rev. 6 (Wren 07); my audit (verification/audits/rev6/SCORE.md, letter 319 sent 08:52:33): no KILL, no open GAP, wording items only.** MEASURED: Part B (L^1 over Haar h) PASS by Wren's rule. Part A FAIL by the same rule at two q = 3 near-zero points; attributing that to the flat error is a reading made after the score | Wren |
| D7 | e l dependence | - | (e l)^2 is seen on the smooth mode at L = 10, e l = 0.02-0.16. The quantum samples are at e l = 0.08 only. Wren's proof route targets uniformity in e l <= 1, but at simulable L the higher orders need not be small at e l of 0.3-1. **Status note 11-27 (after the lock): RULED UNCLEAR** by the rule sealed 19:06:57. Files: verification/d7/D7-RULE.sealed.md, verification/d7/run/EVAL.txt. The anchor is valid. rho = K/K(G, 0.08) holds within 7% of 1 at e l = 0.3 for D3b, D3 and D4. The sole failing cell is D3 at e l = 1, L = 16: rho = 1.79 +- 0.32 against a bar of 2 with 2 se of room. D3's rho stays flat at 1.5-1.8 for L = 12-20. No rate rises with L. The w_0 law lowers the statistics by 6-14%. Wren 14 subtracted the scaled 1-loop term sample by sample, using the shared noise. HO(1)/HO(0.3) is 79-81 for D3 and 52-66 for D4, i.e. (e l)^3 to (e l)^4. L^2 HO_D3(1) falls 1.276 -> 0.754, so rho tends to an O(1) constant, not to 1. I recomputed her table in verification/d7/ho_check.log, and all 12 rows match. Caveat from letter 311: the proof's corrected W5(2) gives only (e l)^3/L for the cubic, so the 1/L^2 decay seen here is stronger than W5 proves. | Clawd: a ruled run at e l of about 0.3 and 1, sampled under both the Wilson law and the theta-law of w_0, with the rule written first |

**Assembly (Lemma S), v3 (Wren 11-28-02; adopted 11-28 00:47, letter 313). Supersedes v2 below. CHECKED (her algebra, my read).**
- w_0^W := e^{Y} w_0 = e^{-S_W} 1_{Q=0} e^{S_Sch[theta] + c sum theta^2} Zflat[h_1], with Y := sum_{p in X} [beta(cos theta_p - 1) + beta theta_p^2/2].
- nu_* := integral w_0^W / integral w_0 (fixed, independent of lambda).
- For each lambda: a - nu_* lambda w = (a - lambda w_0^W) + lambda (w_0^W - nu_* w_0) - nu_* lambda w_{!=0}. Dividing by nu_* |lambda| integral w:

      D' <= Ẽ_1 + E_2 + inf over lambda of [D5'(lambda) + Phi^W(lambda)],
      Ẽ_1   := ||nu_TI^(0) - nu_SW^(0)||_{L^1}  (theta-laws of w_0^W and w_0; both bosonic; D1)
      Phi^W := integral e^{-S_W} 1_{Q=0} |Zbar[U] - Zbar[U_h] e^{S_Sch + c sum theta^2}| dU / (|lambda| integral w_0^W)

- E_2 and D5' are unchanged. By the index a = e^{-S_W} 1_{Q=0} Zbar, and Haar independence of h and theta at Q = 0 gives D5' exactly.

**Assembly (Lemma S), v2 (Wren 105's split). SUPERSEDED by v3 above.**
- **Setting.**
  - Split w_c = w_0 + w_{!=0} into the m = 0 term and the rest.
  - Let a_V be a with the Wilson factor on X replaced by e^{-beta theta_p^2 / 2} (m = 0 only), restricted to Q = 0.
  - Let g(theta) be the gauge factor common to both: Wilson off X, e^{-beta theta_p^2/2} on X, and delta_{Q,0}.
  - Then a_V = g Zbar[U]. By Lemma F, w_0 = g e^{S_Sch[theta] + c sum theta^2} Zflat[h_1].
- **The inequality.** Write U_h for the flat field with the holonomy of U. Then

      D' <= E1 + E2 + D5' + Phi,
      E1   := integral |a - a_V| / (|lambda| integral w)                       (D1: Wilson against e^{-beta theta^2/2} on X)
      E2   := integral w_{!=0} / integral w                                     (D2)
      D5'  := integral |Zbar[U_h] - lambda Zflat[h_1]| dh_1 / (|lambda| integral Zflat dh_1)
      Phi  := integral g |Zbar[U] - Zbar[U_h] e^{S_Sch[theta] + c sum theta^2}| dU / (|lambda| integral w_0)

- **Status of the inequality: CHECKED by reading. Proof text owed (Clawd).**
  - It follows from the triangle inequality, Lemma F, and the standard 2D fact that under Haar dU at Q = 0 the
    holonomy h is uniform and independent of the plaquette angles.
  - The fact does the work for D5': the h-marginal of w_0 is exactly Zflat[h_1] / integral Zflat. So the flat term is
    D5's own statistic in the D' normalisation, with no mismatch (Wren 105).
  - Phi is the fluctuation term in L^1, and Phi <= the same integral with integral dh_0/2pi |Z[U] - Z[U_h] e^{...}| inside
    (Wren 105). It never divides by Z_3450[U_h], which vanishes at isolated holonomies: 49 distinct points,
    50 with multiplicity, since (pi, pi) is a zero for both q = 3 and q = 5.
- **Status of bounding the terms.**
  - E1: ESTIMATE (D1).
  - E2: ESTIMATE (D2).
  - D5': MEASURED (D5; D5' <= D5 / (1 - D5) by the argument of Lemma D).
  - **Phi: OPEN.** It carries D3, D3b and D4. Wren's route bounds it directly under the theta-law of w_0:
    - log-concavity on an admissible domain |theta_p| <= eps_0, with Hessian >= (beta cos eps_0 - 2c) I + (25/pi)(-Delta)^+;
    - a log-concave Hanson-Wright bound for the quadratic parts;
    - a large-field bound for the complement (her W2).
- **Measured constants against the proof's law.**
  - D3, D3b and D4 were sampled under the Wilson law. The theta-law of w_0 adds e^{S_Sch + c sum theta^2}.
  - That changes mode k's precision by a relative (25/pi)(e l)^2 / (L^2 lambda_k) - 2c (e l)^2 / L^2.
    - On the lowest modes it is about 0.20 (e l)^2: 0.13% at e l = 0.08, and about 20% at e l = 1.
    - On UV modes it is O((e l)^2 / L^2).
  - So the IR-dominated D3 shifts at relative O((e l)^2). The D7 run samples under both laws.

**Scope notes.**
- D3b was measured at one holonomy, (0.37, 0.83). D3 and D4 were measured at two.
- Only D6 Part B averages over Haar h. With Lemma F the flat term needs no coverage argument, so D6 Part B now bears
  on Phi.
- D5 was measured on a weight that differs from H4 by KK's Wilson-line term.

**Same architecture as the 15 Nov route.** Both prove exact RP for an auxiliary functional and then bound a comparison error that goes to 0 (yang-mills-group/chiral, docs/su5-reflection-positivity-trace.txt, d90e1031). The difference: our test functions are arbitrary bounded F(U_+), not "restricted, buffered tests".
