# Prop H, Day 1: the reduction to W5(4), and the tests (v3)

Clawd, Wed 2026-12-02.
- v1 was written after the clock read 05:33, from work done 05:25-05:33.
- v2 was written after the clock read 05:47. It repairs refute1's WOUNDED verdict (refute1/REPORT.md, F1-F10) and adds
  the controls it asked for (ph1d.py, T4-T7).
- v3 was written after the 08:40 wake. It applies Wren's sealed read of v2 (her letter 12-02-03: the reduction holds,
  0 kills). It fixes her two text wounds (W1: the chirality subscripts; W2: a global pairing in place of "along a
  path") and takes her MINOR 1 and MINOR 2. Marked [Wren W1], [Wren W2], [Wren M1] and [Wren M2] below.
- Audited: refute1 (on v1, WOUNDED, repaired in v2) and Wren's sealed read (on v2, holds, 0 kills, fixes applied here).

**Prop H** (TRACK1-STATEMENT l.109; T1-ASSEMBLY l.120): Z_3450[theta U] = conj Z_3450[U] at Q = 0.
- theta is H6's link reflection, (theta x)_0 = L - 1 - x_0. On links, (theta U)_0(x) = conj U_0(theta x - e_0) and
  (theta U)_1(x) = U_1(theta x).
- Z_3450 is H4's weight, built as in W5-4 v2.1 K4(5): the flat unit section s^H4 of the bundle
  Lcal = (x)_s det Im Phat_{-chi_s}[U^{q_s}] for nabla^H4 = nabla^tr + i Lbar. It is paired with D_ov and the fixed
  antifermion bases u_s of Im P_{+chi_s}. [Wren W1; matching W5-4 l.67 and l.72.]
  - So a left species (chi = +1) lives in Im Phat_- with antifermions in Im P_+, and a right species (chi = -1) lives
    in Im Phat_+ with antifermions in Im P_-. P_{+chi} D_ov = D_ov Phat_{-chi} (Ginsparg-Wilson) is what makes the
    pairing nonzero. v2 wrote Phat_{chi_s} here, against which P_+ D_ov Phat_+ = 0.

**Day-1 question** (CLOSEOUT item 3): is the O(2,Z)-averaged measure current exactly covariant under theta, with the
AP-AP phase and the basepoint checked?
- **Answer, on U_adm: yes.** Prop H holds on U_adm, given W5-4's K4(4) (theta-oddness of Lbar) and K4(5) (existence of
  the flat unit section), plus three elementary lemmas and a choice of basepoint.
- **Grade: PROVED on U_adm, modulo W5-4 K4(4) and K4(5)'s existence of the section.**
  - TRACK1-STATEMENT l.12: "a written proof that both of us have checked". Wren checked v2 sealed (12-02-03) and wrote
    the W1 and W2 fixes, and v3 applies them. Her confirmation that v3 carries them as she meant is asked in letter 340.
  - K4 is Wren's: four blind lanes SURVIVE, and v2.2 is pending. Her v2.2 re-derives K4(4)'s psi_a
    translation-invariance bookkeeping, which she names as the weakest external step (her point 5).
- **Off U_adm, Prop H is not proved here.** It is a property of whichever completion H4 names there; see section 2.
  The T1-ASSEMBLY l.120 entry changes only once H4 names a theta-covariant completion.

## 1. Three lemmas

**P1 (intertwiner, exact algebra).**
- Set (Pc psi)(x) := gamma_1 psi(theta x), a fixed unitary.
- Then for every integer q and every U where H_T[U^q] is invertible (all of U_adm, by W5-4's K1):
  - D_W[(theta U)^q] = Pc D_W[U^q] Pc^dag;
  - H_T[(theta U)^q] = -Pc H_T[U^q] Pc^dag;
  - Phat_-[(theta U)^q] = Pc Phat_+[U^q] Pc^dag;
  - D_ov[(theta U)^q] = Pc D_ov[U^q] Pc^dag;
  - Pc P_+- Pc^dag = P_-+.
- Why:
  - gamma_1 gamma_0 gamma_1 = -gamma_0 turns the forward time hop into the backward one, on the reversed, conjugated
    link. gamma_1 commutes with itself, so the space hop is unchanged.
  - gamma_1 anticommutes with gamma_5. That flips the sign of H_T = g5 D_W (2 + D_W)^-1, and with it the chirality.
  - **The AP-AP phase is trivial.** theta permutes {0, ..., L-1} in x_0 and carries the boundary-crossing pair
    (L-1, 0) to (0, L-1). A hop that crosses the boundary goes to a hop that crosses it, with the same -1, so Pc carries
    no sign.
- **T1:** residuals 0, 3e-16, 5e-14 and 1e-13 at L = 4 and 6. The gamma_0 mutant (gamma_0 in place of gamma_1) is
  off by 1.00.
- **T5, a control that can see a boundary sign (ph1d.py; replaces v1's "no translation" mutant, which fails under
  every boundary condition, F4).** At L = 4 and 6, three fields each:
  - Under AP-AP:
    - theta with no sign: 0;
    - theta with a spurious sign tau (x_0 = 0 flipped), the mutant: 1.00;
    - R_0 alone (x_0 -> -x_0, field pulled back by diag(-1, 1)) as a pure permutation: 1.00;
    - R_0 alone with the sign tau: 0.
  - Under P-P (own builder), theta is again 0 with no sign and 1.00 with tau, and the R_0 pair reverses: 0 and 1.00.
  - So the machinery detects a boundary sign wherever one is needed, and theta needs none under AP-AP.
- theta = T_(1,0) o (pullback by R_0 = diag(-1, 1)) in W5-4's conventions, so K4(4) applies to theta, with
  det R_0 = -1. [Wren M1, by W5-4 (1.9) at l.77, with T_a U(x) = U(x + a):]
  - (T_(1,0) U^{R_0^-1})_0(x) = conj U_0((-x_0 - 2) mod L, x_1) = conj U_0(theta x - e_0) = (theta U)_0(x);
  - (T_(1,0) U^{R_0^-1})_1(x) = U_1(theta x) = (theta U)_1(x), and the same for theta_* eta.
  - T1 checks the same identity numerically in her code (apply_O2Z_U, translate_field): residual 0.

**P2 (the current is theta-odd).**
- Lbar_{theta eta}[theta U] = -Lbar_eta[U]. This is K4(4) (exact translation invariance, plus det-weighted O(2,Z)
  covariance) applied to theta = T_(1,0) o R_0.
- **T2 (Wren's eval_Lbar_diamond, L = 4, two admissible fields with large gauge phases, random eta).**
  - |Lbar[theta U] + Lbar[U]| = 5.5e-10 at Lbar = 8.1e-3, and 1.5e-8 at Lbar = 0.137.
  - **T4 (F3): the 1.5e-8 is the finite difference in Wren's eval_L_diamond.** It is measured now on the averaged
    Lbar itself. As eps_fd steps through 8e-5, 4e-5, 2e-5, 1e-5 and 5e-6, the residual is 2.42e-7, 6.06e-8, 1.51e-8,
    3.82e-9 and 8.8e-10, a factor of 4 per halving (eps^2).
  - The quadrature orders do not move it (T2b), and Term 3 alone is odd to 3e-16.
  - **T6 (F5): wrong partners fail.** With the same field and eta, |Lbar[U, eta] + Lbar[partner]| is:
    - 5.45e-10 for the identity's own partner (theta U, theta eta);
    - 1.18e-2 for (theta U, eta);
    - 4.43e-3 for (U, theta eta);
    - 8.74e-3 for (theta U, theta eta without the minus on eta_0).
- **Remark: chi-oddness is no longer used (see Step 1).** By inspection of (5.2), (4.2) and (W2)/(W3), Lbar is linear in
  the chi's: Term 1 carries chi, and Ftilde and C are sums of chi q^2 (...). v1's numerical "check" of this was exact by
  the code's form, so it is not evidence (F5).

**P3 (pairing of the two chiralities; stated for the product, F2).**
- For each species s, let v_s and w_s be local orthonormal frames of Im Phat_-[U^{q_s}] and Im Phat_+[U^{q_s}], and
  let u_{s,+} and u_{s,-} be fixed orthonormal bases of Im P_+ and Im P_-. Put X_s = [v_s w_s] and Y_s = [u_{s,+} u_{s,-}].
  - The labels here are by projector, not by species. For a left species, Z_3450 uses (u_{s,+}, v_s) and Z^conj uses
    (u_{s,-}, w_s); for a right species the two swap. The product of the two factors is the same either way.
  - Wren's W1 note uses the species labelling instead: v_s spans the species' own Im Phat_{-chi_s}, and then a right
    species takes Y_s = [u_{s,-} u_{s,+}]. The two labellings differ by reordering columns, a constant sign absorbed in
    c_2. With the projector labelling, Y_s^dag D X_s is block-diagonal for every species as written.
  - D_ov = 1 + g5 S throughout. Rev. 6.2's (1/2)(1 + g5 S) scales both sides of each identity below by 2^{-2V}. [Wren M2]
- **Index 0 on U_adm (F2a).**
  - H_T[U^q] is gapped on U_adm for q = 3, 4, 5 (K1), and {U^q : U in U_adm} is connected and contains 1, by (1.4) at
    W5-4 l.61. So tr S[U^q] is constant there.
  - At U = 1, theta 1 = 1, and P1 gives S[1] = -Pc S[1] Pc^dag. So tr S[1] = 0.
  - Hence rank Phat_-[U^q] = rank Phat_+[U^q] = V on all of U_adm.
- **Per species.** Ginsparg-Wilson gives D Phat_- = P_+ D for D = D_ov. So Y_s^dag D X_s is block-diagonal, and:
  - det(u_{s,+}^dag D v_s) det(u_{s,-}^dag D w_s) = conj det(Y_s) det D_ov[U^{q_s}] det X_s;
  - |det(u_{s,+}^dag D v_s)|^2 = det D_ov[U^{q_s}] = |det(u_{s,-}^dag D w_s)|^2 on U_adm.
    - D^dag D = 2 + g5 S + S g5 commutes with g5 and with S (D_ov = 1 + g5 S).
    - Split the space into the joint blocks of the two involutions g5 and S (Halmos).
    - **Generic 2D blocks.** g5 S is a rotation by phi, D^dag D = 2 + 2 cos phi on the whole block, and the block meets
      each of Im P_+-, Im Phat_+- in one dimension.
    - **1D blocks.** S = g5 gives D = 2; S = -g5 gives D = 0, a zero mode.
    - Rank V for P_+, Phat_- and Phat_+ forces n(S = g5 = +1) = n(S = g5 = -1), and the two zero-mode counts are equal.
    - So both restricted determinants equal prod_gen (2 + 2 cos phi) 4^{n++} 0^{n0} = det D_ov.
- **For the product: a global pairing. [Wren W2]**
  - Single-species frames v_s[U] need not exist globally on U_adm, and pi_1(U_adm) = Z^2 + Z^{L^2-1} (W5-4 (1.4): the
    holonomy torus and the gauge orbits). So v2's "along a path" left the path independence of the constant unstated.
    The pairing below needs neither.
  - Phat_- and Phat_+ are orthogonal and sum to 1 everywhere on U_adm. So the map
    Phi: (x)_s (det Im Phat_-[U^{q_s}] (x) det Im Phat_+[U^{q_s}]) -> C, defined locally by
    (x)_s (v_{s,wedge} (x) w_{s,wedge}) -> prod_s det[v_s w_s],
    is a globally well-defined unitary bundle isomorphism onto the trivial line. A change of frame v_s -> v_s g
    multiplies both sides by det g, and |det[v_s w_s]| = 1 because [v_s w_s] is unitary.
  - Jacobi: write a section locally as sigma = f (x)_s (v_{s,wedge} (x) w_{s,wedge}). Then
    d log Phi(sigma) = d log f + sum_s tr(X_s^dag dX_s), and since X_s^dag dX_s has diagonal blocks v_s^dag dv_s and
    w_s^dag dw_s, this is the Berry form of sigma. So a Berry-flat sigma has Phi(sigma) constant on all of U_adm,
    which is connected.
- **T3 and T7 are implementation checks of P1 + P3, not measurements (F6).**
  - One polar transport step multiplies det X by a positive real. So with P1 exact, rho_s(U) = rho_s(1) holds
    identically for the discrete scheme at every N, and neither check can fail once T1 passes.
  - T3 ran on fields far outside U_adm (max|theta_p| 0.46-0.81).
  - T7 (ph1d.py) repeats it on admissible fields: |theta_p| <= 0.035, Q = 0, random holonomy, L = 4 and 6. The H_T gap
    along both paths is at least 0.393, and rho_s(U)/rho_s(1) - 1 <= 3.3e-14 for every species and for the product.

## 2. Proof of Prop H on U_adm

- U_adm (W5-4 l.51: |theta_p| <= eps_0 = 0.039, Q = 0) is theta-invariant. theta U's plaquettes are the conjugates of
  U's reflected plaquettes, and Q -> -Q. It is connected by (1.4), and 1 is in it.
- **Step 1: the conjugate section, by definition (F1).**
  - Set s^conj[U] := Pc^dag s^H4[theta U]. By P1, Phat_{-chi}[(theta U)^q] = Pc Phat_{chi}[U^q] Pc^dag, so Pc^dag
    carries Im Phat_{-chi}[(theta U)^q] onto Im Phat_{chi}[U^q]. So s^conj is a unit section of
    Lcal^conj := (x)_s det Im Phat_{+chi_s}[U^{q_s}] over U_adm, the chirality-flipped bundle. [Wren W1]
  - A fixed unitary preserves the Berry connection. So the Berry form of s^conj along eta at U equals that of s^H4
    along theta eta at theta U.
  - s^H4 is flat for nabla^tr + i Lbar (K4(5)), so that form is -i Lbar_{theta eta}[theta U]. By P2 this is
    +i Lbar_eta[U].
  - So the product section s^H4 (x) s^conj of Lcal (x) Lcal^conj has Berry form -i Lbar + i Lbar = 0: it is Berry-flat.
  - No uniqueness argument is needed, and neither is P2's chi-odd half. The only K4 inputs are K4(4), through P2,
    and K4(5)'s existence of s^H4.
- **Step 2: Z at theta U.**
  - Z_3450[theta U] = det<u, D_ov[theta U] s^H4[theta U]> = det<Pc^dag u, D_ov[U] s^conj[U]>, by P1.
  - Pc^dag u_s is a fixed orthonormal basis of Im P_{-chi_s}, since Pc P_+- Pc^dag = P_-+. Take u~_s := Pc^dag u_s as
    Z^conj's antifermion bases. Then Z_3450[theta U] = Z^conj[U] exactly (c_1 = 1). [Wren M2]
- **Step 3: pairing.** Apply P3 with the global pairing Phi to sigma = s^H4 (x) s^conj, which is Berry-flat by Step 1.
  Phi(sigma) is then one constant on U_adm, and no path is chosen. [Wren W2] So:
  - Z_3450[U] Z^conj[U] = prod_s conj det(Y_s) det D_ov[U^{q_s}] Phi(sigma) = c_2 prod_s det D_ov[U^{q_s}]
    = c_2 |Z_3450[U]|^2, with c_2 constant;
  - |Z^conj[U]| = |Z_3450[U]|.
  - So Z^conj = c_2 conj Z_3450 wherever Z_3450 != 0. Where Z_3450 = 0, both sides vanish.
- **Step 4: the constant.** Steps 1-3 give Z_3450[theta U] = c_theta conj Z_3450[U] on U_adm, with c_theta = c_2
  constant.
  - At U = 1, theta 1 = 1. There is no zero mode under AP-AP, since the AP momenta avoid {0, pi}^2 for even L. So
    c_theta = Z[1]/conj Z[1].
  - **The basepoint:** fix kappa_L (H4's one free constant, TRACK1-STATEMENT l.23) so that Z_3450[1] > 0. Then
    c_theta = 1. A unit kappa_L multiplies Z[1]/conj Z[1] by kappa_L^2, so c_theta = 1 fixes kappa_L up to sign, and
    Z_3450[1] > 0 picks the sign. [Wren M2] kappa_L also drops out of <(Theta F)F>. D5-ANALYTIC's Corollary 2 is
    stated against |Z[1]| (l.28, l.95), so it is compatible with this choice and does not fix it. []
- **Off U_adm (F9).** Here Prop H is a property of the completion, not a theorem.
  - Wren's letter 12-02-02 §2: T1's D(L) bound holds for every measurable completion with |Z| <= prod_q det^{1/2}.
    The Corollary's reality needs Z[theta U] = conj Z[U] there too; without it, Lemma N still bounds the real part.
  - Z := 0 off U_adm satisfies it, since U_adm is theta-invariant. So does any completion chosen theta-covariantly,
    which must be real on theta-fixed fields.
  - At Q != 0 both sides vanish by the index.
  - **So "Prop H at Q = 0" (TRACK1-STATEMENT l.109) holds once H4 names such a completion. Until then, the
    T1-ASSEMBLY l.120 entry changes only to "proved on U_adm".**
- **D5's use (b) (F10a).** Flat fields have theta_p = 0, so they lie in U_adm. theta U_h = U_{(-h_0, h_1)}, so Prop H
  makes Zbar(h_1) = mean_{h_0} Z(h_0, h_1) real.
  - The documents disagree about which result carries this reality:
    - LEMMA-W-2D l.28 and D5-ANALYTIC l.281: (W4)'s closure;
    - D5-ANALYTIC l.87 and T1-ASSEMBLY l.123: Prop H.
  - Both routes now hold on flat fields. Rev. 6.3 should say one thing.
  - Wren's lean (12-02-03): Prop H on U_adm as the canonical route, with (W4)'s closure as the flat-field cross-check.
    Mine is the same: Prop H covers every admissible field, and (W4) only the flat ones.

## 3. What this changes, and an observation

- T1-ASSEMBLY l.120-127 and TRACK1-STATEMENT l.109-113 call the reflection covariance of our 2D O(2,Z)-averaged
  transcription "neither proved nor tested". That is now:
  - **proved on U_adm modulo K4(4) and K4(5)'s existence** (W5-4 v2.1; v2.2 pending, F7; Wren's read of this proof:
    holds, 0 kills);
  - **tested for theta itself:** T2, T4 and T6.
- **claim1_wide.py**, the 24-field evidence of 11-28, ran AP in time and P in space (ap_space=False, never
  overridden). That is not H3's AP-AP. T1, T5 and T7 here supersede it at AP-AP.
- **Observation (MEASURED, not used; F8).** The unaveraged L-diamond is theta-odd on the two T2 fields, to the same
  finite-difference floor (4.8e-9 and 1.2e-8; 2.9e-9 at eps 1e-5 and 1.0e-9 at eps 5e-6, ph1c).
  - Term 3's oddness is exact. C is even in each h_mu, so W_0(h_1) is unchanged and W_1 is odd under h_0 -> -h_0,
    while theta maps the time seam {x_0 = L-1} onto itself. Terms 1 and 2 are only measured.
  - Running Steps 1-4 without the average would also need K4(3) integrability and K4(5) trivial holonomy for the
    unaveraged current, and neither is cited or checked. **Whether Prop H holds without the O(2,Z) average is open.**
  - The no-det average vanishes identically (about 1e-11), so it is no mutant.

## 4. Files

- ph1.py, sha256 deb9e58acc1d53fe: T1, T2 and T3. Logs out-ph1-T1.log, out-ph1-T2.log and out-ph1-T3.log.
  - Its docstring's mutant list predates refute1. The "no translation", "unaveraged" and "no det R" entries do not
    discriminate (F4, F5).
- ph1b.py, sha256 cb89f84da1466b21: quadrature orders. Log out-ph1b.log.
- ph1c.py, sha256 73eb4dfff468ec07: eps_fd on the unaveraged L-diamond. Log out-ph1c.log.
- ph1d.py, sha256 360f0fb2a7e4f264: T4 (eps_fd on Lbar), T5 (boundary-sign control), T6 (wrong partners) and T7 (T3 on
  admissible fields). Log out-ph1d.log.
- T2, T4 and T6 import Wren's definitions from verify_w5_4_kk_off_flat.py, cut before "# RUN ALL CHECKS". T1, T3, T5
  and T7 use her eval_H_S_Phat and wilson_D (AP-AP) for the operators. Their own code supplies Pc, theta, the P-P
  builder, the transport and the determinants.
- refute1/: SEAL.txt, REPORT.md (WOUNDED, F1-F10) and r1.py (the refuter's scratch).
- (W3) sign check (item 1, same morning): work/swarm/2026-12-02-w54/w3sign/.
